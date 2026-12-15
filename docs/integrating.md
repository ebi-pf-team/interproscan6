# Integrating InterProScan into a Nextflow pipeline

You can add InterProScan 6 directly to your own Nextflow pipelines by including its workflows, instead of running it as a separate pipeline.

!!! note

    InterProScan requires Nextflow **25.10.4 or later**. Your pipeline needs to meet the same requirement.

!!! tip "Example pipeline"

    For a complete, working example of the steps on this page, see [Example 1](https://github.com/ebi-pf-team/interproscan6-pipeline-example/tree/master/example_1) in [interproscan6-pipeline-example](https://github.com/ebi-pf-team/interproscan6-pipeline-example).
    It runs InterProScan and then passes the results to a downstream step. You can clone it and use it as a starting point for your own pipeline.

## 1. Add InterProScan as a Git submodule

Add the InterProScan repository to your pipeline, for example under a `subworkflows` directory:

```bash
git submodule add \
    https://github.com/ebi-pf-team/interproscan6.git \
    subworkflows/interproscan6
```

Check out the release you want to use (replace `6.0.3.0` with the version you need):

```bash
cd subworkflows/interproscan6
git fetch --tags
git checkout 6.0.3.0
cd ../..
```

Record the checked-out commit in your repository:

```bash
git add .gitmodules subworkflows/interproscan6
git commit -m "Add InterProScan 6.0.3.0 as a submodule"
```

## 2. Copy the InterProScan `lib`, `bin` and `assets` files

Nextflow only uses the `lib/`, `bin/` and `assets/` directories of the pipeline that is launched, not those of included workflows. InterProScan needs all three:

- `lib/`: Groovy helper classes and Java libraries
- `bin/`: scripts that InterProScan processes run (for example, `add-xrefs.groovy`)
- `assets/`: placeholder files that InterProScan loads from `${projectDir}/assets`

Copy them into the matching directories of your own pipeline:

```bash
mkdir -p lib bin assets
cp -r subworkflows/interproscan6/lib/* lib/
cp -r subworkflows/interproscan6/bin/* bin/
cp -r subworkflows/interproscan6/assets/* assets/
```

If any of these files are missing, the pipeline fails partway through a run. For example, if `bin/` isn't copied, it fails with `add-xrefs.groovy: command not found`.

!!! tip

    Repeat this step whenever you update the submodule to a new InterProScan release. Copy the files again so they match the new release.

## 3. Configure your pipeline

Include the InterProScan base configuration (`subworkflows/interproscan6/conf/profiles/base.config`) into your pipelines `nextflow.config` and update the parameters as required.

The container images are defined in the InterProScan modules, so you only need to enable a container runtime. To do this, include the matching InterProScan profile, for example:

```groovy
profiles {
    docker        { includeConfig "subworkflows/interproscan6/conf/profiles/docker.config" }
    podman        { includeConfig "subworkflows/interproscan6/conf/profiles/podman.config" }
    'podman-root' { includeConfig "subworkflows/interproscan6/conf/profiles/podman-root.config" }
    singularity   { includeConfig "subworkflows/interproscan6/conf/profiles/singularity.config" }
    apptainer     { includeConfig "subworkflows/interproscan6/conf/profiles/apptainer.config" }
}
```

!!! warning

    The InterProScan images run as a non-root user (`ips`, UID 1000) by default. The Docker and Podman profiles above make containers run as the user who launched Nextflow instead. If you enable Docker or Podman with your own configuration rather than these profiles, set the equivalent run options yourself, or tasks will fail with `Permission denied` when writing to the work directory:

    ```groovy
    docker.runOptions = '-u $(id -u):$(id -g)'
    podman.runOptions = '--userns=keep-id -u $(id -u):$(id -g)'   // rootless Podman
    ```

    See [Choosing a container runtime](usage.md#choosing-a-container-runtime) for details.

If you are running on bare metal (with all dependencies installed locally), you can skip the container profiles. If you use a scheduler such as SLURM or LSF, see [Scaling InterProScan](scaling.md) and the profiles in `conf/profiles/`.

## 4. Include InterProScan in your workflow

Include the `PREPARE_INTERPROSCAN` and `INTERPROSCAN` workflows in your pipeline script:

```groovy
include { PREPARE_INTERPROSCAN; INTERPROSCAN } from './subworkflows/interproscan6/workflows/interproscan.nf'

workflow {
    fasta_file   = channel.fromPath("input.faa")                         // channel of the input FASTA file
    applications = ["cdd", "coils", "mobidblite", "pfam", "smart"]       // list[str], analyses to run (see below)
    apps_config  = file("subworkflows/interproscan6/conf/applications.config") // path to the applications configuration file
    use_gpu      = false                                                 // bool, use GPU acceleration where supported

    data_dir = file("data")                         // path, InterProScan data directory
    data_dir.mkdirs()                               // make sure the data directory exists
    out_dir  = file("results")                      // path, output directory
    out_dir.mkdirs()                                // make sure the output directory exists
    outprefix = out_dir.resolve("input.faa")        // path, prefix for the output files (e.g. results/input.faa.tsv)

    formats                 = ["tsv", "gff3", "json", "xml"]  // list[str], output formats: gff3, json, jsonl, tsv, xml
    interpro_version        = "latest"                        // str, InterPro data release, e.g. "108.0" or "latest"
    interproscan_version    = "6.0.3.0"                       // str, InterProScan version (must match the checked-out release)
    interproscan_name       = "InterProScan"                  // str, name of the InterProScan workflow
    no_matches_api          = false                           // bool, true = do not use the Matches API
    matches_api_url         = "https://www.ebi.ac.uk/interpro/matches/api" // str, URL of the Matches API
    matches_api_chunk_size  = 100                             // int, sequences per Matches API request
    matches_api_max_retries = 3                               // int, maximum retries for Matches API requests
    batch_size              = 5000                            // int, sequences per batch
    sub_batch_size          = 500                             // int, sequences per sub-batch for computationally demanding analyses
    nucleic                 = false                           // bool, true = input contains nucleic acid sequences
    skip_repr_locations     = false                           // bool, true = skip identifying representative locations
    goterms                 = true                            // bool, include GO terms in the output
    pathways                = true                            // bool, include pathway annotations in the output
    globus                  = false                           // bool, true = download data using Globus instead of the EMBL-EBI FTP
    enforce_compatibility   = true                            // bool, check that the InterPro data release is compatible with this InterProScan version

    PREPARE_INTERPROSCAN(apps_config, applications, use_gpu)
    apps_config = PREPARE_INTERPROSCAN.out.apps_config.val    // extract the parsed configuration value

    output_files = INTERPROSCAN(
        fasta_file,
        applications,
        apps_config,
        data_dir,
        outprefix,
        formats,
        interpro_version,
        interproscan_version,
        interproscan_name,
        no_matches_api,
        matches_api_url,
        matches_api_chunk_size,
        matches_api_max_retries,
        batch_size,
        sub_batch_size,
        nucleic,
        skip_repr_locations,
        goterms,
        pathways,
        globus,
        enforce_compatibility
    )

    output_files.view { "Generated output file: ${it}" }
}
```

This runs InterProScan as part of your pipeline. The first time it runs, InterProScan downloads the data for the selected analyses into `data_dir`. Later runs reuse that data.

!!! warning

    The arguments of `INTERPROSCAN` are positional, so you must pass them in the order shown above. The argument list can change between InterProScan releases. If you update the submodule, check the `take:` block in `workflows/interproscan.nf`.

### Analysis names

The `applications` list must use the analysis keys defined in `conf/applications.config`:

`antifam`, `cathgene3d`, `cathfunfam`, `cdd`, `coils`, `deeptmhmm`, `deeptmhmm2`, `hamap`, `interpro_n`, `mobidblite`, `ncbifam`, `panther`, `phobius`, `pfam`, `pirsf`, `pirsr`, `prints`, `prositepatterns`, `prositeprofiles`, `sfld`, `smart`, `superfamily`, `signalp_euk`, `signalp_prok`, `tmbed`

Some of these analyses need extra set-up before they can run. See [Analyses](analyses.md) and [Licensed applications](licensed_applications.md).

## Running specific subworkflows

You can also include the individual InterProScan subworkflows in your pipeline. Check each subworkflow's `take:` block for its inputs.

To prepare (and download, if needed) the InterPro and member database data, include [`INIT_DATABASES`](https://github.com/ebi-pf-team/interproscan6/blob/main/subworkflows/init/databases/main.nf):

```groovy
include { INIT_DATABASES } from './subworkflows/interproscan6/subworkflows/init/databases'
```

To get precalculated matches from the [Matches API](matches_api.md), include [`LOOKUP`](https://github.com/ebi-pf-team/interproscan6/blob/main/subworkflows/lookup/main.nf):

```groovy
include { LOOKUP } from './subworkflows/interproscan6/subworkflows/lookup'
```

To scan the input sequences with the selected analyses, include [`SCAN_SEQUENCES`](https://github.com/ebi-pf-team/interproscan6/blob/main/subworkflows/scan/main.nf):

```groovy
include { SCAN_SEQUENCES } from './subworkflows/interproscan6/subworkflows/scan'
```

## Alternative: run InterProScan with `nextflow run` from a process

If you want the quickest possible set-up, you can run InterProScan as a separate pipeline from inside a process of your own pipeline. You don't need a submodule or any copied files, but InterProScan runs as a black box (see the trade-offs below).

```groovy
process RUN_INTERPROSCAN {
    executor 'local'   // this process only supervises the inner run, so keep it off the scheduler

    publishDir "results", mode: 'copy', saveAs: { f -> file(f).name }

    input:
    path fasta

    output:
    path "results/*.tsv", emit: tsv

    script:
    """
    export NXF_ANSI_LOG=false     # plain log output, readable in .command.log
    export NXF_SYNTAX_PARSER=v2   # needed on Nextflow versions before 26.04

    nextflow run ebi-pf-team/interproscan6 \\
        -r 6.0.3.0 \\
        -profile docker \\
        --input ${fasta} \\
        --outdir results \\
        --outprefix ${fasta.name} \\
        --applications pfam,coils,mobidblite \\
        --formats tsv \\
        --datadir /absolute/path/to/ips6-data
    """
}

workflow {
    RUN_INTERPROSCAN(channel.fromPath("input.faa"))
    // pass RUN_INTERPROSCAN.out.tsv to your downstream processes
}
```

The process has no container: it runs Nextflow on the host, and that inner Nextflow run starts InterProScan's containers. For a working version, see [Example 2](https://github.com/ebi-pf-team/interproscan6-pipeline-example/tree/master/example_2) of the example pipelines.

Compared with including InterProScan's workflows, this approach has these trade-offs:

- **Nextflow and Java must be installed on the host** where the process runs.
- **Resume is all or nothing.** If the inner run fails partway through, running your pipeline again with `-resume` reruns InterProScan from the start.
- **InterProScan's tasks are hidden from your pipeline.** They don't appear in its reports, timeline or trace, and your pipeline's executor and resource settings don't apply to them. To run them on a scheduler, give the inner run a profile such as `-profile slurm,singularity`. The inner run's log is in the `RUN_INTERPROSCAN` task directory (`.command.log`).
- **Use an absolute path for `--datadir`.** Each task runs in its own work directory, so a relative path would download the data again for every run.
