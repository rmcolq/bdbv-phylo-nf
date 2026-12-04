// Postprocessing of BEAST output: combine chain logs and check ESS, reconstruct Ne, then
// combine trees and build the summary tree.

// Combine chain logs, remove burnin and check ESS. A low ESS does not fail the process:
// it is recorded in ess_status.txt (pass / low) so the workflow can stop at the ESS gate.
process postprocess_logs {

  input:
    path logs

  output:
    path "${params.prefix}.combined.log", emit: combined
    path "${params.prefix}.ess_report.txt", emit: report
    path "ess_status.txt", emit: status

  script:
    """
    rc=0
    postprocess_logs.py --logs ${logs} --burnin-percent ${Math.round(params.burnin * 100)} \
        --outdir . --prefix ${params.prefix} --min-ess ${params.min_ess} || rc=\$?
    if [ \$rc -eq 0 ]; then
        echo pass > ess_status.txt
    elif [ \$rc -eq 2 ]; then
        echo low > ess_status.txt
    else
        exit \$rc
    fi
    """
}

// Ne trajectory for the skygrid, exponential and logistic models (the constant model has no
// trajectory; its Ne is in the ESS report). The youngest tip date comes from the .meta.json
// written with the XML, unless --age_of_youngest is given.
process reconstruct_ne {

  input:
    path combined_log
    path xml
    path meta

  output:
    path "${params.prefix}.ne_trajectory.tsv"
    path "${params.prefix}.ne_trajectory.png", optional: true

  script:
    def age_override = params.age_of_youngest != null ? params.age_of_youngest : ''
    """
    age='${age_override}'
    if [ -z "\$age" ]; then
        age=\$(python3 -c "import json; print(json.load(open('${meta}')).get('youngest_tip') or '')")
    fi
    if [ "${params.model}" = "skygrid" ] && [ -z "\$age" ]; then
        echo "ERROR: could not determine the youngest tip date for the SkyGrid Ne reconstruction." >&2
        echo "Regenerate the XML (to get a .meta.json) or set --age_of_youngest." >&2
        exit 1
    fi
    age_arg=""
    [ -n "\$age" ] && age_arg="--age-of-youngest \$age"

    extra=""
    [ "${params.model}" != "skygrid" ] && extra="--bins ${params.ne_bins}"

    tracer_cli.py ${params.model} --log ${combined_log} --burnin 0 --xml ${xml} \
        \$age_arg \$extra -o ${params.prefix}.ne_trajectory.tsv --plot ${params.prefix}.ne_trajectory.png
    """
}

// Combine trees (burnin removal, optional resampling) and summarise with TreeAnnotator.
process postprocess_trees {

  input:
    path trees
    val ess_ok

  output:
    path "${params.prefix}.combined.trees"
    path "${params.prefix}.${params.tree_target}.tree", optional: true

  script:
    def opts = ""
    if ( params.resample )  opts += " --resample ${params.resample}"
    if ( params.tree_hpd )  opts += " --hpd"
    if ( params.tree_kde )  opts += " --kde"
    """
    postprocess_trees.py --trees ${trees} --burnin-percent ${Math.round(params.burnin * 100)} \
        --outdir . --prefix ${params.prefix} --target ${params.tree_target} \
        --heights ${params.tree_heights} ${opts}
    """
}
