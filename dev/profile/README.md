# Profiling the C++ code (Windows)

A sampling profiler for the C++ code of RSiena, for the build that users get
with `install_lto()`: link-time and profile-guided optimization and the AVX2
paths, plus debug information and without stripping. Results of December
2026 are in `dev/CHANGES_robert.md`, section 21.

| File | What it does |
|---|---|
| `sampler.cpp` | A small DLL that samples the stack of the R thread every 1 ms (`SuspendThread`, `RtlVirtualUnwind`) and writes one line of addresses per sample. |
| `build.R` | Compiles `sampler.dll` and installs the profiling build of RSiena into a separate library (`ltoInstall()` with `-g` and `DLLFLAGS` without `-s`). |
| `profile.R` | Runs a workload with the sampler: `MoM`, `ML`, `multi`, `beh` or `large` (n = 300, `dev/verify/bench_large.R`). |
| `analyze.R` | Self and inclusive time per function and self time per source line (`addr2line`, with the symbol table for the functions that `addr2line` does not name with LTO). |

From the repository folder, with Rtools:

```sh
R CMD INSTALL --library=C:/temp/lib_prof .          # once: an RSiena with ltoInstall
Rscript dev/profile/build.R C:/temp/lib_prof          # about 3 minutes
Rscript dev/profile/profile.R C:/temp/lib_prof ML C:/temp/ml.txt
Rscript dev/profile/analyze.R C:/temp/ml.txt C:/temp/lib_prof/RSiena/libs/x64/RSiena.dll 30
```

`build.R C:/temp/lib_prof FALSE` builds without profile-guided
optimization. Only the R thread is sampled, so profile without `nbrNodes`.
Time in `[R.dll]` is R code (the R level of `siena07` and `multi_siena`);
use `Rprof` for that (see `dev/verify/multi_profile.R`).
