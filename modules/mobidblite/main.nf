process RUN_MOBIDBLITE {
    label     'mem_min'
    label     'time_veryshort'
    label     'dynamic'
    container 'interpro/idrpred:1.0.3-1'

    input:
    tuple val(meta), val(meta2), path(fasta)

    output:
    tuple val(meta), val(meta2), path("output.tsv"), emit: results
    tuple val(task.process), val('idrpred'), eval("software-version '^([0-9][^ ]*).*' python -c \"from importlib.metadata import version; print(version('idrpred'))\""), topic: versions

    script:
    """
    idrpred --threads ${task.cpus} ${fasta} output.tsv
    """
}


process PARSE_MOBIDBLITE {
    label    'mem_low'
    label    'time_veryshort'
    executor 'local'

    input:
    tuple val(meta), val(meta2), val(mobidblite_output)

    output:
    tuple val(meta), val(meta2), path("mobidblite.json")

    exec:
    def match = null
    def matches = [:]
    mobidblite_output.eachLine { line ->
        def fields = line.split(/\t/)
        assert fields.size() == 4
        def sequenceId = fields[0]
        def start = fields[1].toInteger()
        def end = fields[2].toInteger()
        def feature = fields[3] != "-" ? fields[3] : null

        if (matches.containsKey(sequenceId)) {
            match = matches[sequenceId]["mobidb-lite"]
        } else {
            def library = new uk.ac.ebi.interpro.SignatureLibraryRelease("MobiDB-lite", "4.0")
            def signature = new uk.ac.ebi.interpro.Signature("mobidb-lite", "disorder_prediction", "consensus disorder prediction", "Region", library, null)
            match = new uk.ac.ebi.interpro.Match("mobidb-lite", signature)
            matches[sequenceId] = [:]
            matches[sequenceId]["mobidb-lite"] = match
        }

        match.addLocation(new uk.ac.ebi.interpro.Location(start, end, feature))
    }

    def filepath = task.workDir.resolve("mobidblite.json")
    filepath.text = groovy.json.JsonOutput.toJson(matches)
}
