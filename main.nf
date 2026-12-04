// BDBV phylodynamics pipeline (Part 2): BEAST XML generation, validation, BEAST run and
// postprocessing (log combining with an ESS gate, Ne reconstruction, tree summary).
// Nextflow port of bin/run.py (the spec); step names follow its STEPS list.

include { generate_xmls; validate_xml; run_beast } from './modules/beast'
include { postprocess_logs; reconstruct_ne; postprocess_trees } from './modules/postprocess'

// Population model -> template, as in bin/config.py TEMPLATE_MAP
def template_map() {
  [ constant:    'templates/GTR_CS.template.xml',
    exponential: 'templates/GTR_EGC.template.xml',
    logistic:    'templates/GTR_LGC.template.xml',
    skygrid:     'templates/GTR_SG.template.xml' ]
}

// Chain output, as opposed to BEAST/pipeline by-products (same rules as bin/run.py)
def is_chain_log(f) {
  f.name.endsWith('.log') && !(f.name =~ /\.(rates|combined|convergence|stdout)\.log$/)
}
def is_chain_trees(f) {
  f.name.endsWith('.trees') && !(f.name =~ /combined|burninRemoved|resampled|history|default|empirical/)
}

workflow {
  if ( !params.alignment && !params.beast_dir )
      error "Provide --alignment (generate XML and run BEAST) or --beast_dir (postprocess existing BEAST output)"
  if ( !template_map().containsKey(params.model) )
      error "Unknown --model '${params.model}'. Choose from: ${template_map().keySet().join(', ')}"
  if ( params.model == 'skygrid' && params.alignment && !params.anchor_date )
      error "--anchor_date is required for the skygrid model"
  if ( !(params.stop_after in [null, 'generate_xmls', 'run_beast']) )
      error "--stop_after must be generate_xmls or run_beast"

  def do_ne = params.reconstruct_ne && params.model != 'constant'

  // ── Generate and validate the BEAST XML, then run BEAST ──────────
  if ( params.alignment ) {
      alignment_ch = channel.value(file("${params.alignment}", checkIfExists:true))
      template_ch  = channel.value(file(params.template ?: "${projectDir}/${template_map()[params.model]}", checkIfExists:true))

      generate_xmls(alignment_ch, template_ch, params.prefix)
      validate_xml(generate_xmls.out.xml, alignment_ch)

      xml_ch  = generate_xmls.out.xml
      meta_ch = generate_xmls.out.meta

      if ( params.stop_after != 'generate_xmls' ) {
          run_beast(generate_xmls.out.xml, params.prefix, validate_xml.out.ok)
          beast_files = run_beast.out.files.flatten()
          logs_ch  = beast_files.filter { f -> is_chain_log(f) }.collect()
          trees_ch = beast_files.filter { f -> is_chain_trees(f) }.collect()
      }
  }
  else {
      // ── Postprocess existing BEAST output ────────────────────────
      if ( do_ne && !params.xml )
          error "Ne reconstruction needs the BEAST XML (and its .meta.json): give --xml, or set --reconstruct_ne false"
      xml_ch  = params.xml ? channel.value(file("${params.xml}", checkIfExists:true)) : channel.empty()
      meta_ch = params.xml ? channel.value(file(params.xml.replaceFirst(/\.xml$/, '.meta.json'), checkIfExists:true)) : channel.empty()

      logs_ch  = channel.fromPath("${params.beast_dir}/*.log", checkIfExists:true).filter { f -> is_chain_log(f) }.collect()
      trees_ch = channel.fromPath("${params.beast_dir}/*.trees", checkIfExists:true).filter { f -> is_chain_trees(f) }.collect()
  }

  if ( !params.stop_after ) {
    postprocess_logs(logs_ch)

    // ESS gate: only continue when ESS is fine, or --force_low_ess is given
    ess_ok = postprocess_logs.out.status
        .filter { f -> params.force_low_ess || f.text.trim() == 'pass' }
        .map { f -> f.text.trim() }

    if ( do_ne )
        reconstruct_ne(postprocess_logs.out.combined.combine(ess_ok).map { log, ok -> log }, xml_ch, meta_ch)

    postprocess_trees(trees_ch, ess_ok)
  }
}

// ESS gate message, printed on completion so it is the last thing on screen.
workflow.onComplete {
  if ( !workflow.success || params.stop_after || params.force_low_ess )
      return
  def status = file("${params.outdir}/postprocess_logs/ess_status.txt")
  if ( status.exists() && status.text.trim() == 'low' ) {
      def beast_where = params.beast_dir ?: "${params.outdir}/beast"
      log.info """
      ==========================================================================
      Stopped at the ESS gate: key parameters have ESS below ${params.min_ess}.

      See ${params.outdir}/postprocess_logs/${params.prefix}.ess_report.txt

      Options:
        1. Run more BEAST chains (or a longer chain), add their logs and trees to
           ${beast_where}, and postprocess with --beast_dir
        2. Continue anyway:

           ${workflow.commandLine} --force_low_ess -resume
      ==========================================================================
      """.stripIndent()
  }
}
