// Step 1, for a pair whose combined genome+construct FASTA already exists --
// one BUILD_REFERENCE wrote on an earlier run, named <genome>__<construct>.fa.
// The FASTA itself is used as it is; all this finds is what BUILD_REFERENCE
// would have handed on with it: the construct's contig name, and the construct
// on its own (for CONSTRUCT_HOMOLOGY and READ_ARCHITECTURE).
//
// The construct is the one contig that is not a host accession, which is the
// same rule everything downstream uses to tell them apart.

process PREBUILT_REFERENCE {
    tag "${tag}"

    input:
    tuple val(tag), path(fasta)

    output:
    tuple val(tag), path("${tag}.contig"),       emit: contig
    tuple val(tag), path("${tag}.construct.fa"), emit: construct_fasta

    script:
    def host_regex = params.host_contig_prefixes.collect { prefix -> "^${prefix}" }.join('|')
    """
    set -euo pipefail

    # One pass over the FASTA: every contig that is not a host accession is
    # written out, and its name recorded. dd, not a direct read, for the same
    # Lustre copy_file_range() reason as in BUILD_REFERENCE.
    dd if=${fasta} bs=4M status=none | awk -v host='${host_regex}' -v names=construct_names.txt '
        /^>/ { name = substr(\$1, 2); keep = (name !~ host); if (keep) print name > names }
        keep
    ' > ${tag}.construct.fa

    touch construct_names.txt
    n=\$(wc -l < construct_names.txt | tr -d ' ')
    if [ "\$n" -ne 1 ]; then
        echo "ERROR: ${fasta} should hold exactly one contig that is not a host accession" >&2
        echo "       (host prefixes: ${params.host_contig_prefixes.join(', ')}), found \$n:" >&2
        sed 's/^/         /' construct_names.txt >&2
        exit 1
    fi

    cp construct_names.txt ${tag}.contig
    echo "construct contig: \$(cat ${tag}.contig)"
    echo "construct length: \$(awk '/^>/ {next} {n += length(\$0)} END {print n}' ${tag}.construct.fa) bp"
    """

    stub:
    """
    touch ${tag}.construct.fa
    echo CONSTRUCT > ${tag}.contig
    """
}
