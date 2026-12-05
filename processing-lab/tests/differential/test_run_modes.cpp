/**
 * End-to-end input modes of the ``ProcessingLab`` binary on the CCP4 insulin
 * frame, with fixtures from ``testdata/run_modes``:
 *
 *   - ``run --image`` (header metadata, default timestamped output directory)
 *   - ``run --image --xds-inp`` (per-field provenance from XDS.INP)
 *   - ``run --xinfo`` (image named by the import)
 *   - ``run --xinfo`` with two sweeps (refused without ``--sweep``)
 *   - ``run --image --image`` (one ``sweep_N`` directory per image)
 *   - ``run --from`` (refined geometry of an earlier run, no autoindexing)
 *   - the repeat inputs (``xds/``, ``xia2/``, ``mosflm/``) reproduce a run
 *     in each run mode
 *   - ``run`` refusals: existing output directory, frames not on disk
 *   - CONTROL script mode with ``--output-dir``
 *   - run records: input.json provenance, process.json lifecycle (completed
 *     and failed), process.md
 *   - --run-mode xds / xia2 / mosflm and the inputs each requires
 *
 * Every run happens in ``<build>/test_output/run_modes``; the test checks that
 * nothing is written into ``testdata/run_modes`` or next to the image.
 * Soft-skips if the insulin image is missing.
 */
#include "mosflm/io/Json.hpp"
#include "test_util.hpp"

#include <gemmi/mtz.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <sys/wait.h>

namespace fs = std::filesystem;

namespace {

fs::path insulin_image() {
    if (const char* env = std::getenv("MOSFLM_IMAGE")) {
        return env;
    }
    const char* ccp4 = std::getenv("CCP4");
    return fs::path(ccp4 && *ccp4 ? ccp4 : "/Applications/ccp4-9") /
           "examples/data/insulin_1_001.img";
}

std::string slurp(const fs::path& p) {
    std::ifstream in(p);
    std::ostringstream s;
    s << in.rdbuf();
    return s.str();
}

/// Copy ``src`` to ``dst`` with ``@IMAGE_DIR@`` filled in.
void render(const fs::path& src, const fs::path& dst, const fs::path& image_dir) {
    std::string text = slurp(src);
    const std::string key = "@IMAGE_DIR@";
    for (auto pos = text.find(key); pos != std::string::npos; pos = text.find(key, pos)) {
        text.replace(pos, key.size(), image_dir.string());
    }
    std::ofstream(dst) << text;
}

void write_text_file(const fs::path& p, const std::string& text) {
    std::ofstream(p) << text;
}

/// Run ``ProcessingLab args`` in ``cwd``; stdout+stderr to ``cwd/<log>``.
int run(const fs::path& cwd, const std::string& args, const std::string& log) {
    const std::string cmd = "cd '" + cwd.string() + "' && '" + std::string(PROCESSINGLAB_BIN) +
                            "' " + args + " > " + log + " 2>&1";
    const int rc = std::system(cmd.c_str());
    return WIFEXITED(rc) ? WEXITSTATUS(rc) : -1;
}

/// Directory listing with sizes and mtimes, to detect stray writes.
std::map<std::string, std::pair<std::uintmax_t, fs::file_time_type>> snapshot(const fs::path& dir) {
    std::map<std::string, std::pair<std::uintmax_t, fs::file_time_type>> out;
    for (const auto& e : fs::directory_iterator(dir)) {
        if (e.is_regular_file()) {
            out[e.path().filename().string()] = {e.file_size(), e.last_write_time()};
        } else {
            out[e.path().filename().string() + "/"] = {0, fs::file_time_type{}};
        }
    }
    return out;
}

bool contains(const std::string& text, const std::string& what) {
    return text.find(what) != std::string::npos;
}

/// The standard outputs, with an MTZ of usable size. Without autoindexing
/// (``run --from``) there is no ``XPARM.XDS`` or ``index.log``.
void check_outputs(const fs::path& dir, const std::string& spots, const std::string& label,
                   bool autoindexed = true) {
    std::vector<std::string> files{"process.log", "process.mtz", "GXPARM.XDS", spots,
                                   "input.json", "process.json", "process.md",
                                   // Repeat inputs for the other run modes.
                                   "xds/XDS.INP", "xds/GXPARM.XDS", "xia2/automatic.xinfo",
                                   "xia2/run_xia2.sh", "mosflm/mosflm.in"};
    if (autoindexed) {
        files.insert(files.end(), {"XPARM.XDS", "index.log", "xds/XPARM.XDS"});
    }
    for (const auto& f : files) {
        CHECK_MSG(fs::exists(dir / f), label + ": missing " + f);
    }
    // Lifecycle finished, no temporary files left by the atomic writes.
    CHECK_MSG(contains(slurp(dir / "process.json"), "\"status\": \"completed\""),
              label + ": process.json not completed");
    CHECK_MSG(!fs::exists(dir / "process.json.tmp"), label + ": stray process.json.tmp");
    if (fs::exists(dir / "process.mtz")) {
        gemmi::Mtz mtz;
        mtz.read_file((dir / "process.mtz").string());
        CHECK_MSG(mtz.nreflections > 500, label + ": MTZ has too few reflections");
    }
}

}  // namespace

int main() {
    const fs::path image = insulin_image();
    if (!fs::exists(image)) {
        std::cout << "run_modes: SKIP (no insulin image; set MOSFLM_IMAGE or CCP4)\n";
        return 0;
    }
    const fs::path fixtures = fs::absolute("testdata/run_modes");
    CHECK_MSG(fs::exists(fixtures / "process.in"), "missing testdata/run_modes");
    const fs::path work = mosflm_test::output_dir("run_modes");
    const fs::path image_dir = fs::absolute(image).parent_path();
    for (const char* f : {"insulin_XDS.INP", "insulin.xinfo", "insulin_two_sweeps.xinfo"}) {
        render(fixtures / f, work / f, image_dir);
    }
    const auto fixtures_before = snapshot(fixtures);
    const auto image_dir_before = snapshot(image_dir);
    const std::string img = "'" + image.string() + "'";

    // 1. run --image: header metadata, default processing_YYYYMMDD_HHMMSS.
    {
        CHECK_EQ(run(work, "run --image " + img, "image_only.out"), 0);
        // The run reports where it wrote (counting processing_* directories
        // would race another test run in the same build tree).
        const std::string out = slurp(work / "image_only.out");
        const std::string key = "Output directory: ";
        const auto pos = out.rfind(key);
        CHECK_MSG(pos != std::string::npos, "run did not report its output directory");
        if (pos != std::string::npos) {
            const fs::path made = out.substr(pos + key.size(), out.find('\n', pos) - pos - key.size());
            CHECK(made.parent_path() == work);
            CHECK(made.filename().string().rfind("processing_", 0) == 0);
            check_outputs(made, "spots.spt", "run --image");
            const std::string log = slurp(made / "process.log");
            CHECK(contains(log, "Wavelength:    0.97900 Å  [image header]"));
            CHECK(contains(log, "Cell:          from autoindexing"));
        }
    }

    // 2. run --image --xds-inp: cell and symmetry from XDS.INP.
    {
        CHECK_EQ(run(work, "run --image " + img + " --xds-inp insulin_XDS.INP --output-dir xds",
                     "xds.out"), 0);
        check_outputs(work / "xds", "spots.spt", "run --xds-inp");
        const std::string log = slurp(work / "xds" / "process.log");
        CHECK(contains(log, "Cell:          78.19 78.19 78.19 90.00 90.00 90.00  [XDS.INP]"));
        CHECK(contains(log, "Space group:   197  [XDS.INP]"));
        CHECK(contains(log, "Image source:  " + image.string() + "  [CLI]"));
    }

    // 3. run --xinfo with no --image: the import names the image.
    {
        CHECK_EQ(run(work, "run --xinfo insulin.xinfo --output-dir xinfo", "xinfo.out"), 0);
        check_outputs(work / "xinfo", "spots.spt", "run --xinfo");
        const std::string log = slurp(work / "xinfo" / "process.log");
        CHECK(contains(log, "[.xinfo]"));
        CHECK(contains(log, "Image source:  " + (image_dir / "insulin_1_001.img").string()));
    }

    // 4. Two sweeps: refused without --sweep (and nothing created); --sweep
    //    picks one, with the wavelength that sweep names.
    {
        CHECK_EQ(run(work, "run --xinfo insulin_two_sweeps.xinfo --output-dir ambiguous",
                     "ambiguous.out"), 2);
        CHECK(contains(slurp(work / "ambiguous.out"), "choose one with --sweep"));
        CHECK(!fs::exists(work / "ambiguous"));
        CHECK_EQ(run(work, "run --xinfo insulin_two_sweeps.xinfo --sweep SWEEP2 --output-dir sweep2",
                     "sweep2.out"), 0);
        CHECK(contains(slurp(work / "sweep2" / "process.log"), "Wavelength:    0.98500 Å  [.xinfo]"));
    }

    // 5. Two images: one sweep_N directory each.
    {
        CHECK_EQ(run(work, "run --image " + img + " --image " + img + " --output-dir multi",
                     "multi.out"), 0);
        check_outputs(work / "multi" / "sweep_1", "spots.spt", "sweep_1");
        check_outputs(work / "multi" / "sweep_2", "spots.spt", "sweep_2");
    }

    // 6. Refusals: an existing output directory is never reused; frames must
    //    exist. Exit code 2, a clear message, nothing created.
    {
        CHECK_EQ(run(work, "run --image " + img + " --output-dir xds", "reuse.out"), 2);
        CHECK(contains(slurp(work / "reuse.out"), "already exists"));
        CHECK_EQ(run(work, "run --image " + img + " --range 1:5 --output-dir badrange",
                     "badrange.out"), 2);
        CHECK(contains(slurp(work / "badrange.out"), "outside frames 1–1"));
        CHECK(!fs::exists(work / "badrange"));
    }

    // 7. CONTROL script mode with --output-dir.
    {
        CHECK_EQ(run(work, "--image " + img + " --output-dir script '" +
                     (fixtures / "process.in").string() + "'", "script.out"), 0);
        check_outputs(work / "script", "insulin.spt", "script mode");
        CHECK(contains(slurp(work / "script" / "process.log"), "***** CONTROL INPUT *****"));
    }

    // 8. A failing stage: process.json ends "failed" with the error, on the
    //    stage that failed; later stages stay pending.
    {
        write_text_file(work / "fail.in", "AUTOINDEX DPS THRESHOLD 15\nGO\nPROCESS 1 TO 1\nGO\nEXIT\n");
        CHECK_EQ(run(work, "--image " + img + " --output-dir failed fail.in", "fail.out"), 1);
        const std::string pj = slurp(work / "failed" / "process.json");
        CHECK(contains(pj, "\"status\": \"failed\""));
        CHECK(contains(pj, "\"error\": \"SpotList: cannot open"));
        CHECK(contains(pj, "\"name\": \"indexing\",\n      \"status\": \"failed\""));
        CHECK(contains(pj, "\"name\": \"defpix\",\n      \"status\": \"pending\""));
        CHECK(contains(pj, "\"name\": \"integrate\",\n      \"status\": \"pending\""));
        CHECK(contains(slurp(work / "failed" / "process.md"), "**Status:** failed"));
    }

    // 9. input.json provenance: CONTROL overrides the header, history kept.
    {
        const std::string ij = slurp(work / "xds" / "input.json");
        CHECK(contains(ij, "\"source\": \"xds_inp\""));
        CHECK(contains(ij, "\"overrides\": [\n        {\n          \"value\": 160,\n          \"source\": \"image_header\""));
    }

    // 10. --run-mode: recorded where parameters come from; inputs that do
    //     not match the mode are refused before anything is created.
    {
        CHECK(contains(slurp(work / "xds" / "input.json"), "\"run_mode\": \"RunMode.PROCESSINGLAB\""));
        CHECK(contains(slurp(work / "script" / "input.json"), "\"run_mode\": \"RunMode.MOSFLM\""));
        CHECK_EQ(run(work, "run --run-mode xds --xds-inp insulin_XDS.INP --output-dir mode_xds",
                     "mode_xds.out"), 0);
        CHECK(contains(slurp(work / "mode_xds" / "input.json"), "\"run_mode\": \"RunMode.XDS\""));
        CHECK(contains(slurp(work / "mode_xds" / "process.log"), "Run mode:        RunMode.XDS"));
        CHECK_EQ(run(work, "run --run-mode xia2 --xinfo insulin.xinfo --output-dir mode_xia2",
                     "mode_xia2.out"), 0);
        CHECK(contains(slurp(work / "mode_xia2" / "process.md"), "`RunMode.XIA2`"));
        CHECK_EQ(run(work, "run --run-mode xds --image " + img + " --output-dir mode_refused",
                     "mode_refused.out"), 2);
        CHECK(contains(slurp(work / "mode_refused.out"), "RunMode.XDS needs --xds-inp"));
        CHECK_EQ(run(work, "run --run-mode mosflm --image " + img + " --output-dir mode_refused",
                     "mode_mosflm.out"), 2);
        CHECK(!fs::exists(work / "mode_refused"));
    }

    // 11. run --from: re-process with the refined cell, geometry and
    //     orientation of an earlier run; no autoindexing.
    {
        CHECK_EQ(run(work, "run --from xds --output-dir from_xds", "from.out"), 0);
        check_outputs(work / "from_xds", "spots.spt", "run --from", /*autoindexed=*/false);
        const std::string log = slurp(work / "from_xds" / "process.log");
        CHECK(contains(log, "Image source:  " + image.string()));  // from input.json
        // 78.42 Å before IDXREF's search could converge (its fixed steps
        // capped each cell edge at ±1 Å); the .xinfo cell is 78.19.
        CHECK(contains(log, "Cell:          78.32 78.32 78.32 90.00 90.00 90.00  [previous run]"));
        CHECK(contains(log, "Distance:      160.00 mm  [previous run]"));
        CHECK(contains(log, "Orientation:   refined matrix, no autoindexing  [previous run]"));
        const std::string pj = slurp(work / "from_xds" / "process.json");
        CHECK(!contains(pj, "\"name\": \"indexing\""));
        CHECK(contains(pj, "\"name\": \"defpix\",\n      \"status\": \"completed\""));
        const std::string ij = slurp(work / "from_xds" / "input.json");
        CHECK(contains(ij, "\"previous_run\": \"" + (work / "xds").string() + "\""));
        CHECK(contains(ij, "\"source\": \"previous_run\""));
        // Refused: --from with --xparm, and a run that did not complete.
        CHECK_EQ(run(work, "run --from xds --xparm xds/GXPARM.XDS --output-dir from_refused",
                     "from_xparm.out"), 2);
        CHECK(contains(slurp(work / "from_xparm.out"), "drop --xparm"));
        CHECK_EQ(run(work, "run --from failed --output-dir from_refused", "from_failed.out"), 2);
        CHECK(contains(slurp(work / "from_failed.out"), "the run is failed"));
        CHECK(!fs::exists(work / "from_refused"));
    }

    // 12. Repeat inputs: xds/XDS.INP, xia2/automatic.xinfo and
    //     mosflm/mosflm.in each reproduce the run they came from.
    {
        const auto integrated = [&](const fs::path& dir) {
            const std::string pj = slurp(dir / "process.json");
            const auto doc = mosflm::io::Json::parse(pj);
            const auto* c = doc.find("integration")->find("counts");
            return c == nullptr ? std::string() : c->find("integrated_reflections")->dump();
        };
        const std::string want = integrated(work / "xds");
        CHECK(!want.empty());
        CHECK_EQ(run(work, "run --run-mode xds --xds-inp xds/xds/XDS.INP --output-dir rep_xds", "rep_xds.out"), 0);
        CHECK_EQ(run(work, "run --run-mode xia2 --xinfo xds/xia2/automatic.xinfo --output-dir rep_xia2",
                     "rep_xia2.out"), 0);
        CHECK_EQ(run(work, "--run-mode mosflm --output-dir rep_mosflm xds/mosflm/mosflm.in", "rep_mosflm.out"), 0);
        for (const char* rep : {"rep_xds", "rep_xia2", "rep_mosflm"}) {
            CHECK_MSG(integrated(work / rep) == want, std::string(rep) + ": " + integrated(work / rep) +
                                                          " vs " + want);
        }
        // The cell and space group survive the .xinfo (USER_CELL, USER_SPACEGROUP I23).
        CHECK(contains(slurp(work / "rep_xia2" / "process.log"),
                       "Cell:          78.19 78.19 78.19 90.00 90.00 90.00  [.xinfo]"));
        CHECK(contains(slurp(work / "rep_xia2" / "process.log"), "Space group:   197  [.xinfo]"));
        // mosflm.in leaves HKLOUT to the new run's --output-dir.
        CHECK(!contains(slurp(work / "xds" / "mosflm" / "mosflm.in"), "HKLOUT"));
        // Version 2 counts: the quality filters add up to the integrated
        // reflections; outputs are relative to the run directory.
        {
            const auto doc = mosflm::io::Json::parse(slurp(work / "xds" / "process.json"));
            const auto& qc = *doc.find("quality")->find("counts");
            double sum = 0.0;
            for (const char* k : {"rejected_misfit_observations", "invalid_sigma_observations",
                                  "systematic_absence_observations", "below_min_i_over_sigma_observations",
                                  "outside_resolution_observations", "accepted_observations"}) {
                sum += qc.find(k)->number();
            }
            CHECK_EQ(sum, qc.find("integrated_reflections")->number());
            CHECK(qc.find("integrated_reflections")->number() ==
                  doc.find("integration")->find("counts")->find("integrated_reflections")->number());
            for (const auto& o : doc.find("outputs")->items()) {
                CHECK_MSG(!fs::path(o.find("path")->string()).is_absolute(), o.find("path")->string());
            }
            const std::string ij = slurp(work / "xds" / "input.json");
            CHECK(contains(ij, "\"length_unit\": \"angstrom\""));
            CHECK(!contains(ij, "angstrom/deg"));
        }
        // process.md lists them relative to the run directory.
        CHECK(contains(slurp(work / "xds" / "process.md"), "- xds_inp: `xds/XDS.INP`"));
        CHECK(fs::exists(work / "rep_mosflm" / "process.mtz"));
    }

    // 13. --cell / --spacegroup override everything, --from included; the
    //     matrix is rebuilt for the given cell. Bad combinations are refused.
    {
        CHECK_EQ(run(work, "run --from xds --spacegroup I213 --cell 78.5 78.5 78.5 90 90 90 --output-dir user_cell",
                     "user_cell.out"), 0);
        const std::string log = slurp(work / "user_cell" / "process.log");
        CHECK(contains(log, "Cell:          78.50 78.50 78.50 90.00 90.00 90.00  [CLI]"));
        CHECK(contains(log, "Space group:   199  [CLI]"));
        CHECK(contains(log, "Orientation:   refined matrix, no autoindexing  [CLI]"));
        CHECK(contains(log, "WARNING: Space group: CLI 199 overrides previous run 197"));
        CHECK(contains(slurp(work / "user_cell" / "process.md"), "- Cell: 78.500 78.500 78.500"));
        CHECK(contains(slurp(work / "user_cell" / "mosflm" / "mosflm.in"), "SYMMETRY 199"));
        CHECK_EQ(run(work, "run --from xds --cell 78 79 78 90 90 90 --output-dir cell_refused", "cell_bad.out"), 2);
        CHECK(contains(slurp(work / "cell_bad.out"), "does not fit space group 197"));
        CHECK_EQ(run(work, "run --from xds --spacegroup P99999 --output-dir cell_refused", "sg_bad.out"), 2);
        CHECK(contains(slurp(work / "sg_bad.out"), "unknown space group 'P99999'"));
        CHECK_EQ(run(work, "run --from xds --cell 78 78 --output-dir cell_refused", "cell_short.out"), 2);
        CHECK(!fs::exists(work / "cell_refused"));
    }

    // 14. Refinement hand-off: --from carries the final model (schema 2)
    //     with an explicit policy; --refine changes it; the policy is
    //     recorded in input.json and what was done in process.json.
    {
        const auto record = [&](const fs::path& dir, const char* name) {
            return mosflm::io::Json::parse(slurp(dir / name));
        };
        // Default: orientation refined, mosaicity re-estimated, the rest
        // fixed; the source run is reproduced.
        const auto src = record(work / "xds", "process.json");
        const auto dflt = record(work / "from_xds", "process.json");
        CHECK(dflt.find("integration")->find("counts")->find("integrated_reflections")->number() ==
              src.find("integration")->find("counts")->find("integrated_reflections")->number());
        const auto& params = *dflt.find("refinement")->find("parameters");
        CHECK(params.find("orientation")->string() == "refined");
        CHECK(params.find("unit_cell")->string() == "fixed");
        CHECK(params.find("mosaicity")->string() == "estimated");
        CHECK(contains(slurp(work / "from_xds" / "process.log"),
                       "Refine:        orientation, mosaicity; fixed: cell, distance, beam, tilt_twist, spindle_axis"));
        // The final model's matrix belongs to its cell.
        const auto& x = *src.find("experiment");
        CHECK(std::fabs(x.find("orientation")->find("unit_cell")->find("a")->number() -
                        x.find("crystal")->find("unit_cell")->find("a")->number()) < 1e-3);

        // --refine orientation: the mosaicity is held at the previous value.
        CHECK_EQ(run(work, "run --from xds --refine orientation --output-dir fix_mosaic", "fix_mosaic.out"), 0);
        const std::string script = slurp(work / "fix_mosaic" / "mosflm" / "mosflm.in");
        CHECK(contains(script, "REFINE ORIENTATION\n"));
        // Emit the AUTOSIGMA-refined mosaicity when one exists, the 0.05°
        // seed otherwise. A 1-frame insulin run typically never refines it.
        {
            const double mosaic =
                src.find("experiment")->find("mosaicity_deg")->number();
            std::ostringstream mosaic_line;
            mosaic_line << std::fixed << std::setprecision(5) << "MOSAIC " << mosaic;
            CHECK(contains(script, mosaic_line.str()));
            if (std::fabs(mosaic - 0.05) < 5e-4) {
                CHECK(contains(script, "MOSAIC 0.05"));
            }
        }
        CHECK(record(work / "fix_mosaic", "process.json").find("refinement")->find("parameters")
                  ->find("mosaicity")->string() == "fixed");
        CHECK(record(work / "fix_mosaic", "input.json").find("experiment")->find("refinement_policy")
                  ->find("mosaicity")->string() == "fixed");

        // --refine orientation,cell refines the cell as well.
        CHECK_EQ(run(work, "run --from xds --refine orientation,cell --output-dir refine_cell", "refine_cell.out"), 0);
        CHECK(contains(slurp(work / "refine_cell" / "mosflm" / "mosflm.in"), "REFINE ORIENTATION CELL\n"));
        CHECK(record(work / "refine_cell", "process.json").find("refinement")->find("parameters")
                  ->find("unit_cell")->string() == "refined");

        // Refused: a fixed mosaicity with nothing to fix it to; unknown names.
        CHECK_EQ(run(work, "run --image " + img + " --refine orientation --output-dir refine_refused",
                     "refine_nomosaic.out"), 2);
        CHECK(contains(slurp(work / "refine_nomosaic.out"), "needs a known mosaicity (--from)"));
        CHECK_EQ(run(work, "run --from xds --refine twist,shape --output-dir refine_refused", "refine_bad.out"), 2);
        CHECK(contains(slurp(work / "refine_bad.out"), "unknown parameter 'shape'"));
        CHECK(!fs::exists(work / "refine_refused"));
    }

    // 15. Staged processing (as DiffractionLab's ProcessingLab window does):
    //     every lattice solution in process.json, one chosen by CHARACTER,
    //     then integration from the index stage's XPARM in a space group of
    //     that lattice (the raw indexing cell is constrained by CELLFIX).
    {
        const auto record = [&](const fs::path& dir) { return mosflm::io::Json::parse(slurp(dir / "process.json")); };
        const fs::path spt = work / "xds" / "spots.spt";
        write_text_file(work / "stage_index.in", "AUTOINDEX DPS THRESHOLD 15 FILE " + spt.string() + "\nGO\nEXIT\n");
        CHECK_EQ(run(work, "--image " + img + " --output-dir stage_index stage_index.in", "stage_index.out"), 0);
        const auto ix = record(work / "stage_index");
        const auto& sols = ix.find("indexing")->find("solutions")->items();
        CHECK_EQ(sols.size(), std::size_t{44});
        CHECK(sols.front().find("rank")->number() == 1.0);
        int selected = 0;
        int ap_character = 0;
        for (const auto& s : sols) {
            selected += s.find("selected")->boolean() ? 1 : 0;
            if (s.find("lattice")->string() == "aP" && ap_character == 0) {
                ap_character = static_cast<int>(s.find("character")->number());
            }
            CHECK(!s.find("space_groups")->items().empty());
        }
        CHECK_EQ(selected, 1);
        CHECK(ix.find("indexing")->find("lastgood_rank")->number() >= 1.0);
        CHECK(contains(slurp(work / "stage_index" / "input.json"), "\"first_frame\": 1"));

        // CHARACTER n selects that solution.
        write_text_file(work / "stage_index_ap.in", "AUTOINDEX DPS THRESHOLD 15 CHARACTER " +
                        std::to_string(ap_character) + " FILE " + spt.string() + "\nGO\nEXIT\n");
        CHECK_EQ(run(work, "--image " + img + " --output-dir stage_index_ap stage_index_ap.in", "stage_ap.out"), 0);
        const auto ap = record(work / "stage_index_ap");
        CHECK(ap.find("indexing")->find("selected_solution")->find("lattice")->string() == "aP");

        // Integration from the index stage: --spacegroup with the raw cell.
        CHECK_EQ(run(work, "run --image " + img + " --xparm stage_index/XPARM.XDS --spacegroup 197 "
                     "--refine all --output-dir stage_integrate", "stage_integrate.out"), 0);
        const auto integ = record(work / "stage_integrate");
        CHECK(integ.find("status")->string() == "completed");
        CHECK(integ.find("experiment")->find("crystal")->find("space_group")->find("number")->number() == 197.0);
        CHECK(contains(slurp(work / "stage_integrate" / "process.log"), "CELLFIX: orientation matrix rebuilt"));
    }

    // Nothing written into the fixtures or next to the image.
    CHECK_MSG(snapshot(fixtures) == fixtures_before, "testdata/run_modes was modified");
    CHECK_MSG(snapshot(image_dir) == image_dir_before, "files written next to the image");

    return mosflm_test::finish("run_modes");
}
