# Provenance of the tested run

`resource_manifest_tested_run.tsv` is the output of
`workflow/scripts/make_resource_manifest.sh` for the full-genome tutorial run
reported in the manuscript (Snellius `genoa`, GSE256519 SRR28074879/SRR28074880).
For each reference resource it records the assembly/release, source URL,
chromosome naming, the sha256 of the file used, the sha256 pinned in
`workflow/scripts/download_refs.sh` and whether they match.

The same reference files and all container images are archived on Zenodo:
https://doi.org/10.5281/zenodo.24636298 . `download_refs.sh` falls back to that
archive automatically; pre-loading the container images from it is optional
(`PRESEED_CONTAINERS=1 bash workflow/scripts/download_refs.sh`).

Regenerate on your own run with:

    bash workflow/scripts/make_resource_manifest.sh            # -> resources/resource_manifest.tsv
