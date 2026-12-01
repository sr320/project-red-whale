/*
 * The assemblies a run is aligned to (PLAN.md §4.1), for every workflow.
 *
 * The species' assemblies are listed once, lead first, in config/species.yaml.
 * A run aligns to all of them unless params.genome_assembly names one (or
 * several, comma-separated): a study may be run on the lead assembly alone
 * and on the other later. Outputs are published per assembly, under
 * <outdir>/<STUDY_ID>/<ASSEMBLY>/, and never mixed.
 */

def speciesConfig() {
    def f = file("${projectDir}/../../config/species.yaml")
    if (!f.exists()) error "${f} is missing; it names the species and its assemblies."
    return new org.yaml.snakeyaml.Yaml().load(f.text)
}

// Every assembly of the species, lead first.
def speciesAssemblies() {
    return speciesConfig().assemblies.collect { it.toString() }
}

// The assemblies this run aligns to, in the order they are recorded: lead first.
def runAssemblies() {
    def named = params.genome_assembly
    def out = named ? named.toString().split(',').collect { it.trim() }.findAll { it } : speciesAssemblies()
    if (!out) error "no assembly to align to: set params.genome_assembly or list assemblies in config/species.yaml"
    if (out.unique(false).size() != out.size()) error "params.genome_assembly names an assembly twice: ${out}"
    return out
}

// Exactly one assembly, for workflows that build one thing per assembly (the SNP mask).
def oneAssembly(String what) {
    def out = runAssemblies()
    if (out.size() != 1) {
        error "${what} is built for one assembly at a time; pass --genome_assembly, one of ${out}"
    }
    return out[0]
}

// <outdir>/<STUDY_ID>[/parts/<PART>]/<ASSEMBLY>: one assembly's results for a study.
def assemblyOutdir(String assembly) {
    return "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${assembly}"
}
