import groovy.json.JsonSlurper

/**
 * Reads the JSON trimming reports that Trim Galore writes, one per read of a paired-end sample.
 */
class TrimGaloreReport {

    /**
     * Parses the read 1 report of the first sample of a `trim_json` channel.
     */
    static Map readR1(Object trim_json) {
        def reports = trim_json[0][1]
        (reports instanceof List ? reports : [ reports ])
            .collect { report -> new JsonSlurper().parse(new File(report.toString())) as Map }
            .find { report -> report.read_number == 1 }
    }

}
