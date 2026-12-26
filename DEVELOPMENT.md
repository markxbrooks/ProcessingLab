# Developing ProcessingLab

Notes for working on ProcessingLab itself. For building and running it,
see [README.md](README.md). For the command-line reference, see
[USAGE.md](USAGE.md).

## Run `./configure` first on a fresh clone

The Makefiles are **not** in git. `configure` generates nine of them —
the seven in `AC_CONFIG_FILES` (`configure.ac`), plus one each under
`third_party/cbf` and `third_party/jpg`, which have their own `configure`
scripts — along with `config.h`, `config.status` and `config.log`. All of
those are generated per machine and are ignored, so a fresh clone has no
top-level `Makefile` and `make` fails until you run:

```bash
./configure                            # or --with-ccp4-prefix=/Applications/ccp4-9
(cd third_party/cbf && ./configure)    # vendored CBFlib has its own configure
```

Nothing in the build ever invoked `third_party/cbf/configure` before, because
`third_party/cbf/Makefile` was committed; `make cbf-lib` just runs
`${MAKE}` in that directory. Run it once per clone. `third_party/jpg` also
ships a `configure`, but nothing currently builds it.

`configure` itself **is** tracked, so this needs no `autoreconf` and no
autotools installation. What is tracked is the input side: `configure.ac`,
`configure`, the nine `Makefile.in`, `config.h.in`, `aclocal.m4`,
`macros/*.m4`, `config.guess` and `config.sub`.

These were tracked until 2026-12-25 and caused repeated merge conflicts:
every `configure` run rewrites them with that machine's `prefix`, installer
and FFTW paths, so a macOS and a Linux checkout fought over the same files
on every merge. Out-of-tree (`VPATH`) builds would be the usual remedy, but
only `third_party/jpg/Makefile.in` is automake-generated and supports
`@srcdir@`; the top-level, `mosflm`, `src/dps/*` and `third_party/cbf`
inputs are hand-written with no `srcdir` handling, so `../configure` from a
build directory would look for sources in the wrong place.

None of this affects `processing-lab` itself: its CMake build reads no
`config.h` and no generated Makefile, and `ctest` passes without
`./configure` having been run at all. The autoconf side exists for the
Fortran `ipmosflm` oracle and the vendored libraries.

## Direct CMake builds

The top-level `make` drives CMake in `processing-lab/build`. To configure
`processing-lab` yourself, build the vendored CBFlib first:

```bash
make -C third_party/cbf
cmake -S processing-lab -B processing-lab/build -DCMAKE_BUILD_TYPE=Release
cmake --build processing-lab/build
ctest --test-dir processing-lab/build --output-on-failure
```

- **Top-level CMake:** `-S .` adds `processing-lab` when
  `PROCESSINGLAB_BUILD_CPP=ON` (the default).
- **Dependencies:** Eigen comes from the system when present; otherwise a
  3.4.0 tarball is downloaded. Gemmi uses FetchContent.
- **DPS:** the Bravais and AutoIndex tests need `lib/dps_index.a` and
  `lib/libdps.a`, from `make dps-lib` (gfortran).
- **HDF5:** HDF5 from Homebrew or CCP4 enables Eiger/NeXus masters.
- **Test output:** tests write under `processing-lab/build/test_output/`,
  never into the source tree.
- **`processinglab_dev`:** developer diagnostics (analytical prediction
  dumps, smoke slices), built in `processing-lab/build/` and never
  installed. See [processing-lab/README.md](processing-lab/README.md).

## Fortran reference implementation (`ipmosflm`)

The amalgamated Fortran under `mosflm/` is built only as a reference for
differential tests. It needs CCP4, and doesn't replace `ProcessingLab`:

```bash
make fortran-oracle                  # → bin/ipmosflm
# or, configured against a CCP4 tree:
./configure --with-ccp4-prefix=/Applications/ccp4-9
make -C mosflm MOSFLM_FORTRAN_ORACLE=1 ipmosflm
cp bin/ipmosflm bin/ipmosflm.oracle  # the pinned copy the tests look for
```

`bin/` is not in git. `bin/ipmosflm.oracle` is just a known-good
`make fortran-oracle` build kept under a second name so rebuilding
`ipmosflm` does not disturb it; `cbf_process_compare` and
`smv_process_compare` look for it there and **soft-skip with exit 0** when it
is absent, so a clone without it loses those two differential comparisons
silently rather than failing. It was tracked until 2026-12-25, which was not
much use to anyone: the committed copy was an arm64 macOS binary, so the
Linux checkout could not run it, and both tests need files that are not in
the repo in any case — CCP4's `examples/data/insulin_1_001.img` for the SMV
comparison and an external CBF for the other. The last committed build is
still recoverable with
`git cat-file blob 2462bc5 > bin/ipmosflm.oracle && chmod +x bin/ipmosflm.oracle`.

`ipmosflm_perf` is unaffected: it benchmarks against CCP4's own
`bin/ipmosflm`, not this copy.

To compare the wall time of `ProcessingLab` and `ipmosflm` on a
known-indexed PROCESS (CCP4's `ipmosflm` by default):

```bash
./processing-lab/tools/bench_ipmosflm_perf.sh
```

To choose the batch-scaling smoothness λ (`CONTROL SCALE`) without
re-integrating once per value:

```bash
cmake --build processing-lab/build --target lambda_sweep
./processing-lab/build/lambda_sweep run_dir/correct.mtz
```

It reads the reflections back from an unscaled PROCESS/CORRECT MTZ and calls
the same `refine_batch_scales` / `compute_data_quality` as a real run, so a
ten-value sweep takes seconds instead of hours and the numbers line up with
CORRECT's own table. Pass `--cell`, `--spacegroup` and `--resolution` to match
the data — the defaults are thaumatin's — and read CC(1/2) rather than R-meas
to spot the over-fitting collapse below λ ≈ 0.1. `--decay` adds the relative-B
term and `--per-shell` prints every resolution shell instead of the two
lowest, which is how to tell a term that helps from one that merely fits. The target is excluded from
`all`. See `doc/PHASE2_SCALING.md` for what the sweep showed.

An experimental build splices the C++ `PREDICT` into the Fortran program:

```bash
cmake -S processing-lab -B processing-lab/build -DMOSFLM_FORTRAN_ORACLE=ON
cmake --build processing-lab/build --target processinglab_predict_hook
make -C mosflm MOSFLM_FORTRAN_ORACLE=1 MOSFLM_CPP_PREDICT=1 ipmosflm
```

## Test fixtures

Some differential tests compare against `ipmosflm` runs on the CCP4 insulin
example. Their MTZs aren't in git. Regenerate them with
`processing-lab/tools/capture_ipmosflm_oracle.sh`. On macOS the script sets
the library path itself, and if a step fails it prints the end of the
`ipmosflm` log.

- **`testdata/oracle/known_indexed/insulin_1_001.mtz`:** run the script
  with CCP4's `ipmosflm`, the default when `bin/ipmosflm` doesn't exist.
- **`testdata/oracle/known_indexed_cpp_predict/insulin_1_001.mtz`:** build
  `ipmosflm` with `MOSFLM_CPP_PREDICT=1` (above), run the script with
  `IPMOSFLM=` pointing at it, and copy the MTZ there.

Tests that need data which isn't present (the insulin image, the thaumatin
master, the 76c1b sweep) skip themselves.
