/*
 * One coordinated parent/children XML bundle per LongPlex pool.
 * Copy this file to LongPlex/modules/build_longplex_dataset.nf.
 * See INTEGRATION.md for the input channel and process configuration.
 */
process BUILD_LONGPLEX_DATASET {
    tag "${meta.pool_ID}"

    input:
    tuple val(meta), val(sample_ids), path(sample_xmls, stageAs: 'samples/*'), path(source_xml, stageAs: 'metadata/source.xml'), path(barcode_map, stageAs: 'metadata/barcodes.csv')
    path(builder_script, stageAs: 'tools/build_longplex_dataset.py')

    output:
    tuple val(meta), path('linked'), emit: bundle
    tuple val(meta), path("linked/${meta.pool_ID}.combined.consensusreadset.xml"), emit: parent

    script:
    def xml_list = sample_xmls instanceof List ? sample_xmls : [sample_xmls]
    if (sample_ids.size() != xml_list.size()) {
        error "Sample names/XML count mismatch for pool ${meta.pool_ID}"
    }
    def samples = (0..<sample_ids.size()).collect { i ->
        [sample_id: sample_ids[i].toString(), xml: xml_list[i].toString()]
    }
    def manifest = groovy.json.JsonOutput.toJson([samples: samples])
    def quote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    def dataset_name = meta.dataset_name ?: "${meta.pool_ID} (combined)"
    def barcode_arg = barcode_map ? "--barcode-map ${quote(barcode_map)}" : ''

    """
    printf '%s\\n' ${quote(manifest)} > samples.json
    python3 ${quote(builder_script)} \\
        --source-xml ${quote(source_xml)} \\
        --pool-id ${quote(meta.pool_ID)} \\
        --name ${quote(dataset_name)} \\
        --samples-json samples.json \\
        --output-dir linked \\
        ${barcode_arg}
    """
}
