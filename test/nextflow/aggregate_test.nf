// Run locally with nextflow run test/nextflow/aggregate_test.nf -profile standard
// and a fresh --outdir. Use --tiers chr20 to exercise a single report.
include { AGGREGATE } from './main.nf'

process MAKE_REPORT {
    input:
    val tier

    output:
    path "realbench.${tier}.json"

    script:
    """
    echo '{"tier":"${tier}","cells":[{"name":"view","tool":"samtools","parity":"PASS"}],"pass":1,"diff":0,"skip":0,"error":0}' > realbench.${tier}.json
    """
}

workflow {
    def tiers = params.tiers.toString().tokenize('[], ').sort()
    MAKE_REPORT(channel.fromList(tiers))
    AGGREGATE(MAKE_REPORT.out.collect())
    AGGREGATE.out[1].subscribe { md ->
        def verdicts = md.text.split('## Per-tier verdicts').last().readLines()
            .findAll { it.startsWith('| ') }.drop(1).sort()
        assert verdicts == tiers.collect { "| ${it} | PASS | 1 | 0 | 0 | 0 |".toString() }
    }
}
