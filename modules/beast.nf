// BEAST steps: XML generation, pre-flight validation and the BEAST run itself.

// One XML per run, from the template for the chosen population model (steps 1 of bin/run.py).
// bin/config.py resolves templates relative to the working directory, so the template is staged
// explicitly and passed with --template.
process generate_xmls {

  input:
    path alignment
    path template
    val prefix

  output:
    path "*.xml", emit: xml
    path "*.meta.json", emit: meta

  script:
    def anchor = params.anchor_date ? "--anchor-date ${params.anchor_date}" : ""
    """
    n=\$(grep -c '>' ${alignment})
    generate_beast_xml.py -a ${alignment} -o . -p ${prefix}.n\$n \
        --model ${params.model} ${params.mat ? '--mat' : '--no-mat'} \
        --template ${template} ${anchor} \
        --grid-interval-days ${params.grid_interval_days} \
        --chain-length ${params.chain_length} --log-every ${params.log_every}
    """
}

// Fails the run if the XML does not pass the pre-flight checks. BEAST waits for it via `ok`.
process validate_xml {

  input:
    path xml
    path alignment

  output:
    val true, emit: ok

  script:
    """
    validate_xml.py ${xml} --alignment ${alignment}
    """
}

// Run BEAST with its native multi-chain support and convergence monitoring. run_beast.py exits 2
// when BEAST finished but not every parameter converged; as in bin/run.py that is a warning, and
// the ESS gate after log postprocessing decides whether to go on.
process run_beast {
  cpus params.beast_threads
  memory params.beast_memory
  time params.beast_time

  input:
    path xml
    val prefix
    val validated

  output:
    path "beast_out/*", emit: files
    path "beast_status.txt", emit: status

  script:
    def xmx_mb = (task.memory.toMega() * 0.85) as int
    def opts = ""
    if ( params.checkpoint_every )   opts += " --checkpoint-every ${params.checkpoint_every}"
    if ( params.convergence_every )  opts += " --convergence-every ${params.convergence_every}"
    if ( params.chain_threads )      opts += " --chain-threads ${params.chain_threads}"
    if ( params.seed != null )       opts += " --seed ${params.seed}"
    if ( !params.convergence )       opts += " --no-convergence"
    """
    # BEAST's wrapper defaults to half the RAM as Java heap; give it most of the task's memory instead
    export BEAST_XMX=${xmx_mb}m
    threads=\$(effective_cpus.sh ${task.cpus})
    rc=0
    run_beast.py --xml ${xml} --outdir beast_out --prefix ${prefix} \
        --num-chains ${params.num_chains} --chain-length ${params.chain_length} \
        --log-every ${params.log_every} --threads \$threads ${opts} || rc=\$?
    if [ \$rc -eq 0 ]; then
        echo converged > beast_status.txt
    elif [ \$rc -eq 2 ]; then
        echo not_converged > beast_status.txt
    else
        exit \$rc
    fi
    """
}
