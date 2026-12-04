// shared/database.nf - Reference database bundle resolution and validation.
//
// A "bundle" is a directory holding every reference the pipeline needs for one
// reference set, in a fixed layout:
//
//   <db>/
//   |-- db.yml                 optional metadata; every key optional
//   |-- blastn_db.fa           nt reference, headers accession|subtype|segment
//   |-- nextclade/             one directory per segment, uppercase (HA/, NA/, ...)
//   `-- snpeff/
//       |-- snpEff.config      its data.dir is overridden at runtime by -dataDir
//       `-- <genome>/          snpEffectPredictor.bin etc.
//
// The <genome>/ directories sit directly under snpeff/, which is what -dataDir is
// pointed at. snpEff's own install nests them one level deeper under data/; a bundle
// does not, because snpeff/ is already the per-bundle directory that level provided.
//
// The filenames are fixed on purpose. A bundle is identified by its layout, so this
// file is the only place that knows where anything inside one lives; the bundle root is
// the only path the caller supplies.
//
// Bundles may be partial. Each workflow declares the components it consumes and only
// those are validated: SHORT_READ requires 'blastn' (and picks up snpeff annotation
// when the bundle happens to carry it), PAFTOOLS requires 'blastn' and 'snpeff',
// NEXTCLADE requires 'nextclade'.
//
// SHORT_READ uses the one --db bundle. In FASTA mode each sample carries its own bundle
// (the sample sheet's DB column, else --db), so one run can hold several. With --db_dir,
// a sample without a DB cell gets the --db_dir bundle its HA and NA match best.
// --db_dir is a directory of bundles, each holding one subtype, no two sharing one.

import org.yaml.snakeyaml.Yaml

// The canonical segment set. Nextclade datasets are resolved using these labels directly,
// and coordinate_conversion shards its map by exactly these labels.
@groovy.transform.Field
List DB_SEGMENTS = ['PB2', 'PB1', 'PA', 'HA', 'NP', 'NA', 'M', 'NS']


def db_layout_help() {
    return """
Expected bundle layout:

  <db>/
    db.yml                                       (optional metadata)
    blastn_db.fa                                 (nt reference; headers accession|subtype|segment)
    nextclade/{PB2,PB1,PA,HA,NP,NA,M,NS}/        (reference.fasta + genome_annotation.gff3 each)
    snpeff/snpEff.config
    snpeff/<genome>/snpEffectPredictor.bin

Not every component is needed by every workflow; see docs/database_bundles.md.
""".stripIndent()
}


// snakeyaml turns an unquoted `version: 2025-07-07` into a java.util.Date. Render it back
// in UTC -- formatting in local time would shift the day and silently misreport the DB
// version in the provenance record.
def db_version_string(value) {
    if (value == null) {
        return 'unknown'
    }
    if (value instanceof Date) {
        def formatter = new java.text.SimpleDateFormat('yyyy-MM-dd')
        formatter.setTimeZone(java.util.TimeZone.getTimeZone('UTC'))
        return formatter.format(value)
    }
    return value.toString()
}


def read_db_metadata(root) {
    def manifest = root.resolve('db.yml')
    if (!manifest.exists()) {
        return [:]
    }
    def parsed = null
    try {
        parsed = new Yaml().load(manifest.text)
    }
    catch (Exception e) {
        error "ERROR: could not parse ${manifest}: ${e.message}"
    }
    if (parsed == null) {
        return [:]
    }
    if (!(parsed instanceof Map)) {
        error "ERROR: ${manifest} must contain a YAML mapping, found ${parsed.getClass().simpleName}."
    }
    return parsed
}


// Segments whose Nextclade dataset directory is missing or incomplete. Checked up front
// because the alternative is a confusing failure inside nextclade_run_batch, several
// minutes into a run, for a dataset that was never going to work.
def incomplete_nextclade_segments(nextclade_dir) {
    return DB_SEGMENTS.findAll { segment ->
        def dataset = nextclade_dir.resolve(segment)
        !dataset.isDirectory() ||
            !dataset.resolve('reference.fasta').exists() ||
            !dataset.resolve('genome_annotation.gff3').exists()
    }
}


// Genomes with a database actually built under snpeff/. Identified by the presence of the
// predictor rather than by directory name, because a <genome>/ directory that exists but
// is empty is the one bundle defect that survives a whole run: snpEff answers with an
// empty ANN= on every record instead of failing, so the run publishes unannotated VCFs
// and exits 0.
def built_snpeff_genomes(snpeff_dir) {
    if (!snpeff_dir.isDirectory()) {
        return []
    }
    return snpeff_dir.list().findAll { entry ->
        snpeff_dir.resolve(entry).resolve('snpEffectPredictor.bin').exists()
    }.sort()
}


// Resolve a bundle root into the paths and metadata the workflows consume, validating
// the components named in `required` (a subset of ['blastn', 'nextclade', 'snpeff']).
def resolve_db(String path, List required) {

    if (!path || path == 'NO_FILE') {
        error "ERROR: --db (or a sample sheet DB value) must be set to a reference database bundle.\n" + db_layout_help()
    }

    def root = file(path)
    if (!root.exists()) {
        error "ERROR: reference database bundle ${path} does not exist."
    }
    if (!root.isDirectory()) {
        error "ERROR: reference database bundle ${path} is not a directory; it must be a bundle root.\n" + db_layout_help()
    }

    def blastn        = root.resolve('blastn_db.fa')
    def nextclade     = root.resolve('nextclade')
    def snpeff_dir     = root.resolve('snpeff')
    def snpeff_config  = snpeff_dir.resolve('snpEff.config')
    def snpeff_genomes = built_snpeff_genomes(snpeff_dir)

    def present = [
        blastn:    blastn.exists(),
        nextclade: nextclade.isDirectory(),
        snpeff:    snpeff_config.exists() && snpeff_genomes,
    ]

    def problems = []
    required.each { component ->
        if (present[component]) {
            return
        }
        switch (component) {
            case 'blastn':
                problems << "  missing nucleotide BLAST reference: ${blastn}"
                break
            case 'nextclade':
                // The single most likely mistake is pointing at the dataset directory
                // itself rather than at the bundle that contains it.
                if (root.resolve('HA').isDirectory()) {
                    problems << "  missing ${nextclade} -- ${path} looks like a Nextclade dataset\n" +
                                "  directory rather than a bundle root (it contains HA/). Pass its parent instead:\n" +
                                "    --db ${root.parent}"
                }
                else {
                    problems << "  missing Nextclade dataset directory: ${nextclade}"
                }
                break
            case 'snpeff':
                if (!snpeff_config.exists()) {
                    problems << "  missing SnpEff config: ${snpeff_config}"
                }
                if (!snpeff_genomes) {
                    problems << "  no built SnpEff database under ${snpeff_dir}\n" +
                                "  (expected ${snpeff_dir}/<genome>/snpEffectPredictor.bin)"
                }
                break
            default:
                problems << "  unknown database component '${component}'"
        }
    }

    // Reported alongside any structural problems above rather than only after they are
    // fixed, so one failed run surfaces everything wrong with the bundle.
    if (present.nextclade && required.contains('nextclade')) {
        def incomplete = incomplete_nextclade_segments(nextclade)
        if (incomplete) {
            problems << "  Nextclade datasets missing or incomplete for: ${incomplete.join(', ')}\n" +
                        "  (each needs ${nextclade}/<segment>/{reference.fasta,genome_annotation.gff3})"
        }
    }

    if (problems) {
        error "ERROR: incomplete reference database bundle at ${root}:\n" +
              problems.join('\n') + '\n' + db_layout_help()
    }

    def meta = read_db_metadata(root)
    def name = meta.name ?: root.name

    return [
        root:               root,
        name:               name,
        version:            db_version_string(meta.version),
        // Named separately from `name` so a bundle can be renamed on disk without
        // changing the reference labels already written into published coordinate maps.
        nextclade_ref_name: meta.nextclade_ref_name ?: name,
        blastn:             blastn,
        nextclade:          nextclade,
        snpeff_dir:         snpeff_dir,
        snpeff_config:      snpeff_config,
        snpeff_genomes:     snpeff_genomes,
        has_blastn:         present.blastn,
        has_nextclade:      present.nextclade,
        has_snpeff:         present.snpeff,
        meta:               meta,
    ]
}


// Resolve every bundle in `paths` with resolve_db, keyed by bundle name. The name labels
// run-level outputs, so two different bundles may not share one.
def resolve_dbs(List paths, List required) {
    def dbs = paths.collect { resolve_db(it, required) }.unique { it.root }
    def clashes = dbs.countBy { it.name }.findAll { it.value > 1 }.keySet()
    if (clashes) {
        error "ERROR: different bundles share the name ${clashes.join(', ')}; give each a distinct name in its db.yml."
    }
    return dbs.collectEntries { [(it.name): it] }
}


def db_summary(Map db) {
    def components = [
        db.has_blastn    ? 'blastn'    : null,
        db.has_nextclade ? 'nextclade' : null,
        db.has_snpeff    ? 'snpeff'    : null,
    ].findAll().join(', ')

    return "${db.name} (version: ${db.version}; components: ${components ?: 'none'})\n" +
           "                      ${db.root}"
}


// Bundle roots in a --db_dir directory: its immediate subdirectories (symlinks followed)
// that hold blastn_db.fa or nextclade/. Other subdirectories, such as an archive/, are
// skipped with a warning; a bundle with only one of the two still fails validation.
def db_dir_paths(String path) {
    def root = file(path)
    if (!root.isDirectory()) {
        error "ERROR: --db_dir ${path} is not a directory of reference database bundles."
    }
    def (bundles, skipped) = root.list().sort().collect { root.resolve(it) }.findAll { it.isDirectory() }
        .split { it.resolve('blastn_db.fa').exists() || it.resolve('nextclade').isDirectory() }
    if (skipped) {
        // warn1 prints a message once; db_dir_paths runs several times per run.
        log.warn1 "--db_dir ${path}: ignoring ${skipped*.name.join(', ')} (no blastn_db.fa or nextclade/)"
    }
    if (!bundles) {
        error "ERROR: --db_dir ${path} holds no bundle directories (none contain blastn_db.fa or nextclade/)."
    }
    return bundles*.toString()
}


// Resolve every bundle in a --db_dir directory, keyed by name like resolve_dbs. Selection
// picks a bundle per subtype, so each must hold exactly one subtype and no two the same one.
def resolve_db_dir(String path, List required) {
    def dbs = resolve_dbs(db_dir_paths(path), (required + ['blastn']).unique())
    def subtypes = dbs.collectEntries { name, db ->
        [(name): db.blastn.readLines().findAll { it.startsWith('>') }.collect { it.split(/\|/)[1] }.unique().sort()]
    }
    def mixed = subtypes.findAll { it.value.size() != 1 }
    if (mixed) {
        error "ERROR: each --db_dir bundle must hold one subtype; found ${mixed.collect { name, s -> "${name}: ${s.join(', ')}" }.join('; ')}"
    }
    def shared = subtypes.groupBy { it.value[0] }.findAll { it.value.size() > 1 }
    if (shared) {
        error "ERROR: --db_dir bundles must not share a subtype; ${shared.collect { subtype, m -> "${subtype}: ${m.keySet().join(', ')}" }.join('; ')}"
    }
    return dbs
}
