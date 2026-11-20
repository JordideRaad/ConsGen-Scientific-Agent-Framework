# Local tools

Binaries live here but are not committed (see `.gitignore`). Decision: ADR 0001.

## PLINK 2

- Build: PLINK v2.0.0-b.1.4 64-bit (7 Nov 2026), Windows 64-bit standard (not AVX2)
- Download: https://s3.amazonaws.com/plink2-assets/beta1/plink2_win64_20261107.zip
  (from https://www.cog-genomics.org/plink/2.0/)
- Install: unzip into `tools/plink2/` so that `tools/plink2/plink2.exe` exists
- SHA-256 of `plink2.exe`: `b57537f14734f15325bf2dd5d2de431308e025a66cabc1b1494249ee1d7142b9`
- Check: `tools/plink2/plink2.exe --version`
- Lookup order in code: the `PLINK2` environment variable, then `tools/plink2/plink2.exe`,
  then `plink2` on `PATH`.

The zip also contains `ldsc.exe`, `mtag.exe` and `vcf_subset.exe`; this project does not use them.
