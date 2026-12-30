#!/usr/bin/env nextflow

/*
 * Cite as:
 * NeMu: a comprehensive pipeline for accurate reconstruction of neutral mutation spectra from evolutionary data
 * https://doi.org/10.1093/nar/gkae438
 * Authors: Bogdan Efimenko, Konstantin Popadin, Konstantin Gunbin
 */

/* Requirements:
 * Nextflow 25.10, seqkit, taxonkit, BLAST+, Python 3.12, mafft, macse, goalign, iqtree2, newick_utils
 * pymutspec 0.0.15 (Python lib)
 */

// --- Global Parameters ---

// Inputs/Outputs
params.input = ""

// Databases & Tools
params.db = ""
params.taxdump = ""

// Pipeline Logic
params.inputType = "cds"
// protein, cds, noncds
params.speciesName = ""
// Override species name
params.gencode = 1
params.maxHits = 2000
// Max tblastn hits per query
params.minIdentSpecies = 80
// tblastn percent identity, species hits
params.minCovSpecies = 0.5
// tblastn query coverage, species hits
params.minIdentOutgroup = 70
// tblastn percent identity, outgroup hit
params.minCovOutgroup = 0.5
// tblastn query coverage, outgroup hit
params.minSeqs = 4
// Min sequences to proceed
params.minMuts = 5
// Min reconstructed mutations to derive a spectrum
params.threads = 1
params.saveIntermeds = false
// Keep MSA scratch files in the task directory
params.help = false
// Show help message
params.verbose = false
// Verbose output for debugging (parsing of protein sequences from multifasta)

// MSA & Tree
params.outgroupId = "OUTGRP"
// Manually specify outgroup sequence ID for 'nucleotide' input
params.aligned = false
// 'nucleotide' input can be pre-aligned
params.msaMode = "auto"
// auto, macse (accurate codon alignment), mafft_macse (fast codon alignment), mafft
params.maxGapSeq = 0.5
// Drop sequences with a larger gap fraction
params.maxGapSite = 0.5
// Drop alignment columns with a larger gap fraction
params.treefile = ""
// Provide pre-computed tree path to skip tree building
params.model = "GTR+FO+G4+I"
// IQ-TREE Model
params.modelAsr = "GTR+FO+G4+I"
// ASR Model
params.treeShrink = true
// Prune long branches with TreeShrink
params.treeShrinkQuantile = 0.1
// TreeShrink branch-length quantile
params.outgroupTopN = 5
// Keep OUTGRP when it is among this many longest branches

// Mutation Extraction
params.rateCutoff = 0
// 0 = no cutoff // TODO pass a list of rate categories
params.proba = true
// Weight mutations by ancestral-state probability
params.minProba = 0.3
// Minimum ancestral-state probability
params.phyloCoef = true
// Downweight deep branches // TODO improve the coefficient

// Spectra Calculation
params.plot = true
// Generate plots

// Subsets of mutations to derive spectra for
params.internalBranches = false
// Also derive spectra for internal branches
params.terminalBranches = false
// Also derive spectra for terminal branches
params.perBranch = false
// Also derive one spectrum per branch

// Type of spectra that will be aggregated to main output table 'spectra_total.tsv'. Can be 'syn', 'syn4f', 'nonsyn', 'all'
// params.spectraType      = "syn"  // TODO implement
// params.calc192          = true   // TODO implement
params.minMuts192 = 16
// Minimum observations per 192-class context


process PREPARE_TAXONOMY {
    input:
    path species_list
    path taxdump_dir

    output:
    path "parsed_taxonomy.txt"

    script:
    """
    export TAXONKIT_DB=${taxdump_dir}

    # derive the taxids for input species names, but also keep numeric taxids if they were provided directly
    taxonkit name2taxid ${species_list} | awk -F'\t' -v OFS="\t" '\$1 ~ /^[0-9]+\$/ { \$2 = \$1 } { print }' > species_taxids.txt

    if [ ! -s species_taxids.txt ]; then
        : > lineages.txt
        echo '{}' > taxonlist.json
        : > parsed_taxonomy.txt
        exit 0
    fi

    # derive family and species ignoring input taxid/species_name level. 
    # Note that some taxids have no species or family ranks, or input is a family
    # lineages.txt columns: 
    # input_species,taxid,lineage,fam_sp,fam_sp_taxids
    taxonkit lineage --taxid-field 2 species_taxids.txt | taxonkit reformat -t -f "{f},{s}" --lineage-field 3 > lineages.txt

    # Prepare a single id list for taxonkit list --ids.
    tx_list_to_parse=\$(cut -f5 lineages.txt | tr ',' '\n' | awk '/^[0-9]+\$/' | sort -nu | paste -sd ',' -)
    if [ -z "\$tx_list_to_parse" ]; then
        tx_list_to_parse=\$(cut -f2 species_taxids.txt | paste -sd ',' -)
    fi

    if [ -n "\$tx_list_to_parse" ]; then
        taxonkit list --ids "\$tx_list_to_parse" --json > taxonlist.json
    else
        echo '{}' > taxonlist.json
    fi

    # extract paths to leaf nodes (species) for lineage parsing in the next step
    cat taxonlist.json | jq -r 'paths(objects | select(length == 0)) | join(",")' > paths.csv

    cut -f5 lineages.txt > fam_sp_taxids.csv

    : > descendants.txt

    # iterate over family and species taxids and extract their lineages from taxonlist.json
    mkdir -p sp_lineage fam_lineage fam_lineage_excl_sp
    while IFS=, read -r fam_taxid sp_taxid; do
        echo "Processing \$fam_taxid and \$sp_taxid"
        
        echo \$sp_taxid > sp_lineage/\${sp_taxid}.txt
        cat taxonlist.json | jq --arg tax \$sp_taxid -r '.[\$tax]  | paths(objects | select(length == 0)) | join("\n")' | sort -nu >> sp_lineage/\${sp_taxid}.txt
        sp_lineage_lst=\$(paste -sd ',' sp_lineage/\${sp_taxid}.txt)

        if [ -n "\$fam_taxid" ]; then
            # caching of entire relatives taxid list
            if [ ! -f fam_lineage/\${fam_taxid}.txt ]; then
                cat taxonlist.json | jq --arg tax \$fam_taxid -r '.[\$tax] | paths(objects | select(length == 0)) | join("\n")' | sort -nu > fam_lineage/\${fam_taxid}.txt
            fi

            # exclude taxids of current species from relatives taxid list
            grep -vf sp_lineage/\${sp_taxid}.txt fam_lineage/\${fam_taxid}.txt > fam_lineage_excl_sp/\${fam_taxid}.txt
            fam_lineage_lst=\$(paste -sd ',' fam_lineage_excl_sp/\${fam_taxid}.txt)
        else
            fam_lineage_lst=
        fi
        
        paste <(echo "\$sp_lineage_lst") <(echo "\$fam_lineage_lst") >> descendants.txt

    done < fam_sp_taxids.csv
    
    # combine lineages and descendants into final taxonomy file if their line numbers match
    if [ \$(wc -l < lineages.txt) -ne \$(wc -l < descendants.txt) ]; then
        echo "WARNING: Line count mismatch between lineages and descendants. Check the intermediate files for details."
        exit 1
    else
        paste <(cat lineages.txt) <(cat descendants.txt) >> parsed_taxonomy.txt
    fi
    """
}

process TBLASTN {
    tag "${id}"
    cpus params.threads
    errorStrategy 'ignore'

    input:
    tuple val(id), val(species_name), val(sequence)
    val db_path
    path parsed_taxonomy
    val gencode
    val max_target_seqs

    output:
    tuple val(id), path("blast_species.tsv"), path("blast_outgroup.tsv")

    script:
    outfmt = "6 saccver pident length qlen gapopen sstart send evalue bitscore sframe"
    """
    # Save query
    echo ">${id}" > query.fa
    echo "${sequence}" >> query.fa

    # extract species and family taxids for the given species name from parsed_taxonomy
    awk -F'\t' -v OFS="\t" -v name="${species_name}" '
        \$1 == name {print}
    ' ${parsed_taxonomy} > matched_species.txt

    if [ ! -s matched_species.txt ]; then
        echo "No matching species found in taxonomy for ${species_name}. Break execution of blast."
        touch blast_species.tsv blast_outgroup.tsv
        exit 0
    fi

    cut -f6 matched_species.txt | tr "," "\n" | sort -n > species_taxids.txt
    cut -f7 matched_species.txt | tr "," "\n" > family_taxids.txt
    
    # 1. Species BLAST
    if [ -s species_taxids.txt ]; then
        echo "Running Species BLAST..."
        tblastn -query query.fa -db ${db_path} -db_gencode ${gencode} \
            -max_target_seqs ${max_target_seqs} \
            -evalue 0.0001 -num_threads ${task.cpus} \
            -taxidlist species_taxids.txt -no_taxid_expansion \
            -outfmt "${outfmt}" \
            -out blast_species.tsv || touch blast_species.tsv
    else
        echo "No species taxids found. Skipping Species BLAST."
        touch blast_species.tsv
    fi

    # 2. Outgroup BLAST (Relatives)
    if [ -s family_taxids.txt ]; then
        echo "Running Outgroup BLAST..."
        # Only need top 10 hits to find a good outgroup
        tblastn -query query.fa -db ${db_path} -db_gencode ${gencode} \
            -max_target_seqs 10 \
            -evalue 0.0001 -num_threads ${task.cpus} \
            -taxidlist family_taxids.txt -no_taxid_expansion \
            -outfmt "${outfmt}" \
            -out blast_outgroup.tsv || touch blast_outgroup.tsv
    else
        echo "No relative taxids found. Skipping Outgroup BLAST."
        touch blast_outgroup.tsv
    fi
    """
}

process FILTER_AND_EXPORT {
    tag "${id}"
    cpus params.threads
    errorStrategy 'ignore'

    input:
    tuple val(id), path(records_species), path(records_relatives)
    val db_path

    output:
    tuple val(id), path("sampled_sequences.fasta"), env("OUTGRP_ID"), emit: seqs
    path "blast_filtering_log.txt"

    script:
    """
    filter_blast.py "${records_species}" "${records_relatives}" extract_coords.txt \
        --min-ident-species ${params.minIdentSpecies} \
        --min-cov-species ${params.minCovSpecies} \
        --min-ident-outgroup ${params.minIdentOutgroup} \
        --min-cov-outgroup ${params.minCovOutgroup} \
        >> blast_filtering_log.txt

    OUTGRP_ID=""
    if grep -q "Selected Outgroup:" blast_filtering_log.txt; then
        OUTGRP_ID=\$(sed -n 's/.*Selected Outgroup: \\([^,]*\\).*/\\1/p' blast_filtering_log.txt)
    fi

    # 4. Extract
    if [ -s extract_coords.txt ]; then
        blastdbcmd -db ${db_path} -entry_batch extract_coords.txt -outfmt %f -out sampled_sequences.fasta
    else
        touch sampled_sequences.fasta
    fi
    """
}

process ENCODE_AND_RMDUP {
    tag "${id}"
    errorStrategy 'ignore'

    input:
    tuple val(id), path(sequences), val(OUTGRP_ID)

    output:
    tuple val(id), path("seqs_unique.fasta"), path("encoded_headers.txt"), env('NUM_SEQS')

    script:
    """
    # Uppercase so MSA, IQ-TREE and pymutspec see consistent DNA letters
    seqkit seq -u -w 0 "${sequences}" > sequences_upper.fasta
    seqkit replace -p .+ -r "seq_{nr}" -w 0 < sequences_upper.fasta > encoded_raw.fasta

    if [ -z "${OUTGRP_ID}" ]; then
        mv encoded_raw.fasta encoded.fasta
    else
        # check the number of OUTGRP_ID in the fasta file
        #n_outgrp=\$(seqkit grep -nrC -p "${OUTGRP_ID}" sequences_upper.fasta)
        #if [ "\$n_outgrp" -gt 1 ]; then
        #    echo "ERROR: Outgroup ID '${OUTGRP_ID}' found \$n_outgrp times in the fasta file. Exiting (id: ${id})."
        #    exit 1
        #fi
        # Map the original header that matches OUTGRP_ID onto the encoded seq_{nr} id.
        outgrp_encoded=\$(match_outgroup.py sequences_upper.fasta encoded_raw.fasta "${OUTGRP_ID}")
        if [ -z "\$outgrp_encoded" ]; then
            echo "WARNING: Outgroup ID '${OUTGRP_ID}' not found among original headers. Continuing without OUTGRP rename."
            mv encoded_raw.fasta encoded.fasta
        else
            echo "Mapping original outgroup '${OUTGRP_ID}' (encoded as \$outgrp_encoded) to OUTGRP"
            seqkit replace -p "^\${outgrp_encoded}\$" -r "OUTGRP" -w 0 < encoded_raw.fasta > encoded.fasta
        fi
    fi

    # Save mapping (encoded id -> original header), aligned by record order
    codes=\$(seqkit seq -ni < ./encoded.fasta)
    original_names=\$(seqkit seq -n < ./sequences_upper.fasta)
    paste <(echo "\$codes") <(echo "\$original_names") > encoded_headers.txt

    # seqkit rmdup -s keeps the first copy. The protein path appends the outgroup
    # last, so move OUTGRP to the front before deduplication.
    if grep -qE '^>OUTGRP\$' encoded.fasta; then
        seqkit grep -p 'OUTGRP' encoded.fasta > og.fasta
        seqkit grep -v -p 'OUTGRP' encoded.fasta > rest.fasta
        cat og.fasta rest.fasta > encoded_og_first.fasta
    else
        cp encoded.fasta encoded_og_first.fasta
    fi
    seqkit rmdup -D duplicated.txt -P -s -w 0 < encoded_og_first.fasta > seqs_unique.fasta
    NUM_SEQS=\$(grep -c '^>' ./seqs_unique.fasta || true)
    """
}

process MSA {
    tag "${id}"
    cpus params.threads
    errorStrategy 'ignore'

    input:
    tuple val(id), path(sequences), path(encoded_headers), val(num_seqs)
    val gencode
    val msa_mode

    output:
    tuple val(id), path("msa.fasta"), path("alignment.log"), env('NUM_SEQS_FLT')

    script:
    // THRESHOLDS
    LARGE_DATA_CUTOFF = 50
    // Switch to Big Data workflow if seqs > this
    MIN_SEQ_LEN = 100
    // Pre-filter: remove sequences shorter than 100bp
    MAX_GAP_SEQ = params.maxGapSeq
    MAX_GAP_SITE = params.maxGapSite

    """
    SAVE_INTERMEDS=${params.saveIntermeds}
    # Scratch alignments are removed when the task ends. --saveIntermeds keeps them.
    cleanup_msa() {
        if [ "\$SAVE_INTERMEDS" = true ]; then
            return 0
        fi
        rm -f og_keep.fasta input_clean_no_og.fasta input_clean.fasta
        rm -f 1_trimmed.fasta 2_repaired.fasta 3_ungapped.fasta 4_protein.faa 5_aligned_protein.faa
        rm -f raw_alignment.fasta raw_alignment_AA.fasta sanitized_alignment.fasta
        rm -f filtered_sites.fasta filtered_seqs.fasta og.fasta rest.fasta filtered_og_first.fasta
    }
    trap cleanup_msa EXIT

    echo "--- STARTING MSA ---" > alignment.log
    echo "[0/5] Pre-filtering short sequences (<${MIN_SEQ_LEN}bp)..." >> alignment.log
    # Keep OUTGRP even if it is shorter than the length cutoff
    if grep -qE '^>OUTGRP(\$|[[:space:]])' "${sequences}"; then
        seqkit grep -r -p '^OUTGRP\$' "${sequences}" > og_keep.fasta
        seqkit grep -r -v -p '^OUTGRP\$' "${sequences}" | seqkit seq -m ${MIN_SEQ_LEN} -g > input_clean_no_og.fasta
        cat og_keep.fasta input_clean_no_og.fasta > input_clean.fasta
    else
        seqkit seq -m ${MIN_SEQ_LEN} -g "${sequences}" > input_clean.fasta
    fi
    SEQ_COUNT=\$(grep -c "^>" input_clean.fasta || true)
    echo "Sequences remaining: \$SEQ_COUNT" >> alignment.log

    NUM_SEQS_FLT=0
    if [ "\$SEQ_COUNT" -lt 2 ]; then
        echo "ERROR: Fewer than 2 sequences after length filter" >> alignment.log
        : > msa.fasta
    else
        # MSA Mode Selection
        if [ "${msa_mode}" = "auto" ]; then
            if [ "\$SEQ_COUNT" -gt "${LARGE_DATA_CUTOFF}" ]; then
                msa_mode_sh="mafft_macse"
            else
                msa_mode_sh="macse"
            fi
        else
            msa_mode_sh="${msa_mode}"
        fi

        # ALIGNMENT
        if [ "\$msa_mode_sh" = "mafft_macse" ]; then
            # Big Data Strategy (Trim -> MacseRepair -> Mafft -> MacseBackTrans)
            macse -prog trimNonHomologousFragments \
                -seq input_clean.fasta -gc_def "${gencode}" \
                -out_NT 1_trimmed.fasta

            macse -prog alignSequences \
                -seq 1_trimmed.fasta -gc_def "${gencode}" \
                -out_NT 2_repaired.fasta \
                -max_refine_iter 0 -local_realign_init 0

            sed 's/-//g' 2_repaired.fasta > 3_ungapped.fasta

            macse -prog translateNT2AA \
                -seq 3_ungapped.fasta -gc_def "${gencode}" \
                -out_AA 4_protein.faa

            mafft --thread "${task.cpus}" --auto --quiet 4_protein.faa > 5_aligned_protein.faa

            macse -prog reportGapsAA2NT \
                -align_AA 5_aligned_protein.faa \
                -seq 3_ungapped.fasta -out_NT raw_alignment.fasta

        elif [ "\$msa_mode_sh" = "macse" ]; then
            # Pure MACSE
            macse -prog alignSequences \
                -seq input_clean.fasta -gc_def "${gencode}" \
                -out_NT raw_alignment.fasta \
                -out_AA raw_alignment_AA.fasta
        
        elif [ "\$msa_mode_sh" = "mafft" ]; then
            mafft --thread "${task.cpus}" --auto --quiet input_clean.fasta > raw_alignment.fasta
        fi

        if [ ! -s raw_alignment.fasta ]; then
            echo "ERROR: Alignment produced no sequences" >> alignment.log
            : > msa.fasta
        else
            # SANITIZING
            if [ "\$msa_mode_sh" != "mafft" ]; then
                macse -prog exportAlignment \
                    -align raw_alignment.fasta \
                    -gc_def "${gencode}" \
                    -ambi_OFF \
                    -codonForInternalStop "NNN" -codonForFinalStop "---" \
                    -codonForInternalFS "NNN" -codonForExternalFS "---" \
                    -out_NT sanitized_alignment.fasta \
                    -out_stat_per_seq macse_stat_per_seq.csv \
                    -out_stat_per_site macse_stat_per_site.csv
            else
                mv raw_alignment.fasta sanitized_alignment.fasta
            fi

            # POST-ALIGNMENT FILTERING
            # For codon alignments, drop whole codon columns so the reading frame is preserved.
            # For nucleotide (mafft) alignments, per-site gap cleaning is fine.
            if [ "\$msa_mode_sh" = "mafft" ]; then
                goalign clean sites -c "${MAX_GAP_SITE}" -i sanitized_alignment.fasta -o filtered_sites.fasta
                goalign clean seqs -c "${MAX_GAP_SEQ}" -i filtered_sites.fasta -o filtered_seqs.fasta
            else
                clean_codon_gaps.py sanitized_alignment.fasta filtered_seqs.fasta "${MAX_GAP_SITE}" "${MAX_GAP_SEQ}"
            fi
            if [ ! -s filtered_seqs.fasta ]; then
                echo "WARNING: No sequences left after gap filtering" >> alignment.log
                : > msa.fasta
            else
                if grep -qE '^>OUTGRP(\$|[[:space:]])' filtered_seqs.fasta; then
                    seqkit grep -p 'OUTGRP' filtered_seqs.fasta > og.fasta
                    seqkit grep -v -p 'OUTGRP' filtered_seqs.fasta > rest.fasta
                    cat og.fasta rest.fasta > filtered_og_first.fasta
                else
                    cp filtered_seqs.fasta filtered_og_first.fasta
                fi
                seqkit rmdup -P -s -w 0 < filtered_og_first.fasta > msa.fasta
            fi

            echo "--- Alignments Stats ---" >> alignment.log
            seqkit stats sanitized_alignment.fasta msa.fasta >> alignment.log || true

            # N-content warning (seqkit --base-content is percent 0-100)
            seqkit fx2tab --name --base-content N msa.fasta | \
                awk -F'\\t' '{n=\$2+0; if (n>20) print \$1 " has high N content (" \$2 "%)"}' >> alignment.log || true
            NUM_SEQS_FLT=\$(grep -c "^>" msa.fasta || true)
        fi
    fi
    """
}


process BUILD_TREE {
    tag "${id}"
    cpus params.threads
    errorStrategy 'ignore'

    input:
    tuple val(id), path(sequences)
    val model
    val run_treeshrink

    output:
    tuple val(id), path("msa_filtered.fasta"), path("tree_rerooted.nwk")

    script:
    QUANTILE = params.treeShrinkQuantile
    OUTGROUP_TOP_N = params.outgroupTopN
    """
    echo "Building tree"
    # TODO add bootstrap support
    # TODO check modelfinder work
    iqtree2 -s ${sequences} -m ${model} -nt ${task.cpus} --prefix ml

    # Set OUTGRP_PARAM to "-x OUTGRP" if outgroup is present, else empty string
    if grep -q '^>OUTGRP' "${sequences}"; then
        OUTGRP_PARAM="-x OUTGRP"
    else
        OUTGRP_PARAM=""
    fi

    nseq=\$(grep -c '^>' ${sequences} || true)
    if [ ${run_treeshrink} = true ] && [ \$nseq -gt 10 ]; then
        # TreeShrink can abort on its own (for example a zero bandwidth on equal branches).
        # Keep the IQ-TREE tree so this gene is not dropped.
        if run_treeshrink.py -t ml.treefile -O treeshrink -o . -q ${QUANTILE} \$OUTGRP_PARAM \
            && [ -s treeshrink.treefile ]; then
            mv treeshrink.treefile treeshrink.nwk
        else
            echo "WARNING: TreeShrink failed for ${id}; continuing with the unpruned tree" >&2
            cp ml.treefile treeshrink.nwk
        fi
    else
        mv ml.treefile treeshrink.nwk
    fi

    # Determine if OUTGRP is present in the resulting tree
    if nw_labels treeshrink.nwk | grep -qx 'OUTGRP'; then
        # Check outgroup "quality"
        nw_distance -m p -s f -n treeshrink.nwk > branches.txt
        LC_ALL=C sort -grk 2 branches.txt > branches.txt.sorted
        
        # Prune bad outgroup if needed (simple heuristic: if branch to OUTGRP has not so large length)
        # TODO scale this rank with tree size, for example min(outgroupTopN, nseq/20)
        head -n ${OUTGROUP_TOP_N} branches.txt.sorted > branches.txt.top5
        if grep -qw OUTGRP branches.txt.top5; then
            nw_reroot -l treeshrink.nwk OUTGRP > tree_rerooted.nwk
        else
            nw_prune treeshrink.nwk OUTGRP | nw_reroot - > tree_rerooted.nwk
        fi
    else
        # No explicit outgroup present: root on the longest branch
        nw_reroot -l treeshrink.nwk > tree_rerooted.nwk
    fi

    # drop sequences not present in the tree
    nw_labels -I tree_rerooted.nwk  > leaves.txt
    seqkit grep -f leaves.txt -w 0 ${sequences} > msa_filtered.fasta
    seqkit stats ${sequences} msa_filtered.fasta # sanity check
    """
}

process INCLUDE_USER_TREE {
    tag "${id}"
    errorStrategy 'ignore'

    input:
    tuple val(id), path(sequences)
    path treefile

    output:
    tuple val(id), path("msa_filtered.fasta"), path(treefile)

    script:
    """
    # drop sequences not present in the tree
    nw_labels -I "${treefile}"  > leaves.txt
    seqkit grep -f leaves.txt -w 0 ${sequences} > msa_filtered.fasta
    """
}

process ASR {
    tag "${id}"
    cpus params.threads
    errorStrategy 'ignore'

    input:
    tuple val(id), path(sequences), path(tree)
    val model

    output:
    tuple val(id), path(sequences), path("tree.nwk"), path("iqtree_anc.state"), path("rates.tsv")

    script:
    """
    iqtree2 -te ${tree} -s ${sequences} -m ${model} -asr -nt ${task.cpus} --prefix asr --rate
    mv asr.rate rates.tsv

    if grep -q OUTGRP asr.treefile; then
        nw_reroot -l asr.treefile OUTGRP | sed 's/;/ROOT;/' > tree.nwk
    else
        nw_reroot asr.treefile | sed 's/;/ROOT;/' > tree.nwk
    fi

    iqtree_states_add_part.py asr.state iqtree_anc.state
    rm asr.state
    """
}

process DRAW_TREE {
    tag "${id}"

    input:
    tuple val(id), path(tree), path(nodes_mapping)

    output:
    tuple val(id), path("tree.svg"), path("tree.png")

    script:
    """
    cut -f2 "${nodes_mapping}" | sed 's/[^A-Za-z0-9_]/_/g' | cut -c 1-20 > cleaned_headers.txt
    paste <(cut -f1 "${nodes_mapping}") cleaned_headers.txt > nodes_mapping_cleaned.txt
    
    nw_rename ${tree} nodes_mapping_cleaned.txt > tree_renamed.nwk
    nw_display -s -b 'visibility:hidden' -i 'visibility:hidden' tree_renamed.nwk > tree.svg
    
    # Convert SVG -> PNG
    rsvg-convert tree.svg -o tree.png || python3 -c "
try:
    from cairosvg import svg2png
    svg2png(url='tree.svg', write_to='tree.png')
except Exception as e:
    print('ERROR: No SVG->PNG converter found (rsvg-convert or cairosvg).')
    open('tree.png', 'wb').close()
    "
    """
}

process MUT_EXTRACTION {
    tag "${id}"
    cpus params.threads
    errorStrategy 'ignore'

    input:
    tuple val(id), path(sequences), path(tree), path(internal_states), path(rates)
    val gencode
    val proba_arg
    val uncertainty_coef
    val cons_cat_cutoff

    output:
    tuple val(id), path("observed_mutations.tsv"), path("expected_freqs.tsv"), emit: mutations
    // tuple val(id), path(sequences), path(tree), path("mut_extraction.log")
    tuple val(id), path("mut_extraction.log"), emit: logs

    script:
    // path "expected_mutations.tsv.gz"
    """
    # --threads ${task.cpus}
    ARGS="--gencode ${gencode} --no-mutspec --outdir mout --syn --syn4f --nonsyn"
    if [ ${cons_cat_cutoff} -gt 0 ]; then
        ARGS="\$ARGS --rates ${rates} --cat-cutoff ${cons_cat_cutoff}"
    fi
    if [ ${proba_arg} = "true" ]; then
        ARGS="\$ARGS --proba --pcutoff ${params.minProba}"
    fi
    if [ ${uncertainty_coef} = "true" ]; then
        ARGS="\$ARGS --phylocoef"
    else
        ARGS="\$ARGS --no-phylocoef"
    fi

    alignment2iqtree_states.py ${sequences} terminal_states.state

    collect_mutations.py --tree ${tree} --states terminal_states.state --states ${internal_states} \
        \$ARGS 

    mv mout/* .
    mv mutations.tsv observed_mutations.tsv
    mv run.log mut_extraction.log
    if [ -f expected_mutations.tsv ]; then
        gzip expected_mutations.tsv
    fi
    """
}

process DERIVE_SPECTRA {
    tag "${id}"
    errorStrategy 'ignore'

    input:
    tuple val(id), path(obs_muts), path(exp_freqs)
    val plot
    val internal
    val terminal
    val branch_spectra
    val proba_arg

    output:
    path "ms12syn_labeled.txt", emit: syn_spectrum
    path "ms192syn_labeled.txt", optional: true, emit: syn192_spectrum
    tuple val(id), path("*.tsv"), optional: true, emit: spectra_data
    tuple val(id), path("*.png"), optional: true, emit: spectra_plots

    script:
    """
    nmuts=`cat ${obs_muts} | wc -l`
    if [ \$nmuts -lt 2 ]; then
        echo "ERROR: There are no reconstructed mutations." >&2
        exit 1
    fi

    ARGS="--exclude OUTGRP,ROOT --mnum192 ${params.minMuts192} --syn --syn4f --all --nonsyn"
    if [ "${plot}" = "true" ]; then
        ARGS="\$ARGS --plot -x png"
    fi
    if [ "${proba_arg}" = "true" ]; then
        ARGS="\$ARGS -p --proba_cutoff ${params.minProba}"
    fi

    # TODO replace mean_expected_mutations.tsv with exp_muts if needed
    # TODO fix error "After filtration observed 0 mutations" 36__K10914
    
    # Main Calculation
    calculate_mutspec.py -b ${obs_muts} -e ${exp_freqs} -o . \$ARGS
    
    if [ ! -f ms12syn.tsv ]; then
        echo "ERROR: Synonymous spectrum was not written." >&2
        exit 1
    fi

    # Internal
    if [ "${internal}" = "true" ]; then
        calculate_mutspec.py -b ${obs_muts} -e ${exp_freqs} -o . \$ARGS --subset internal
        # Cleanup
        if [ -f mean_expexted_mutations_internal.tsv ]; then rm mean_expexted_mutations_internal.tsv; fi
    fi
    
    # Terminal
    if [ "${terminal}" = "true" ]; then
        calculate_mutspec.py -b ${obs_muts} -e ${exp_freqs} -o . \$ARGS --subset terminal
        if [ -f mean_expexted_mutations_terminal.tsv ]; then rm mean_expexted_mutations_terminal.tsv; fi
    fi
    
    # Branch Spectra
    if [ "${branch_spectra}" = "true" ]; then
        calculate_mutspec.py -b ${obs_muts} -e ${exp_freqs} -o . \$ARGS --branches
    fi
     
    # add column ${id} to output tsv file 
    # TODO replace by awk
    python3 -c "
import pandas as pd
df = pd.read_csv('ms12syn.tsv', sep='\\t')
df['QueryId'] = '${id}'
df.to_csv('ms12syn_labeled.txt', sep='\\t', index=False)
    "

    if [ -s ms192syn.tsv ]; then
        python3 -c "
import pandas as pd
df = pd.read_csv('ms192syn.tsv', sep='\\t')
df['QueryId'] = '${id}'
df.to_csv('ms192syn_labeled.txt', sep='\\t', index=False)
        "
    fi
    """
}

// process AMINO_ACID_STUFF TODO

process CHECK_INPUT_TYPE {
    input:
    path fasta

    output:
    tuple path(fasta), env("TYPE")

    script:
    """
    TYPE=\$(seqkit seq -u "${fasta}" | seqkit stats -T | tail -1 | cut -f3) 
    """
}

process WRITE_README {
    output:
    path "readme.txt"

    script:
    """
    cat > readme.txt <<- EOM
    Output structure:

    TODO update after all changes

    outputDir
    ├── parsed_id_name
    │   ├── encoded_headers.txt             # Mapping of encoded headers to original headers
    │   ├── expected_freqs.tsv              # 
    │   ├── images
    │   │   ├── ms12all.png
    │   │   ├── ms12ff.png
    │   │   ├── ms12nonsyn.png
    │   │   ├── ms12syn.png
    │   │   ├── ms192all.png
    │   │   ├── ms192ff.png
    │   │   ├── ms192syn.png
    │   │   ├── tree.png
    │   │   └── tree.svg
    │   ├── iqtree_anc.state
    │   ├── mean_expexted_mutations.tsv
    │   ├── ms12all.tsv
    │   ├── ms12ff.tsv
    │   ├── ms12nonsyn.tsv
    │   ├── ms12syn.tsv
    │   ├── ms192all.tsv
    │   ├── ms192ff.tsv
    │   ├── ms192syn.tsv
    │   ├── msa_filtered.fasta
    │   ├── mut_extraction.log
    │   ├── observed_mutations.tsv
    │   ├── rates.tsv
    │   ├── seqs_unique.fasta
    │   └── tree.nwk
    ├── readme.txt
    └── spectra_total.tsv

    EOM
    """
}

// Helper: Check dependencies
def commandExists(command: String) -> boolean {
    def proc = ["bash", "-c", "command -v ${command}"].execute()
    proc.waitFor()
    return proc.exitValue() == 0
}

def fastaHasOutgroup(path, outgroupId) -> boolean {
    // Case-sensitive, and the same three checks as match_outgroup.py:
    // record id, then a header token, then a substring.
    if (!outgroupId) {
        return false
    }
    def og = outgroupId.toString()
    def found = false
    path.text
        .split('\n')
        .each { line ->
            if (found) {
                return null
            }
            if (line.startsWith('>')) {
                def header = line.substring(1)
                def parts = header.tokenize()
                def hid = parts ? parts[0] : ""
                if (hid == og) {
                    found = true
                    return null
                }
                def toks = header.replace('|', ' ').replace(';', ' ').replace(':', ' ').tokenize()
                if (toks.any { it == og }) {
                    found = true
                    return null
                }
                if (header.contains(og)) {
                    found = true
                }
            }
        }
    return found
}

def printHelpMessage(version: String, params) {
    println(
        """
N E M U   P I P E L I N E  ${version}
================================
A comprehensive pipeline for accurate reconstruction of neutral mutation spectra from evolutionary data.
https://doi.org/10.1093/nar/gkae438

Usage: nextflow run main.nf --input <input_fasta> [options]

TODO update to latest

Main options:
    --input FILE            Input FASTA file (required)
                            If input type is "protein", a multi-FASTA with one or several 
                            amino acid sequences are required (header format: ">ID [Species name/Taxid]"). 
                            If input type is "cds" or "noncds", one or several fasta files 
                            with orthologous sequences (including outgroup) are required
    --inputType STRING      Type of input sequences: 
                            protein, cds, noncds (default: cds)
    --gencode NUM           Genetic code table (default: 1)
                            Used for codon-aware alignment and annotation of mutations

Nextflow options:
    -with-report FILE       Generate execution report
    -with-trace FILE        Generate execution trace
    -with-timeline FILE     Generate execution timeline
    -output-dir, -o DIR     Specify output directory (default: ./results)
    -queue-size, -qs NUM    Specify the number of tasks to run in parallel

Common options:
    --threads NUM           Number of threads to use (default: 1) TODO update description
    --saveIntermeds BOOL    Keep MSA scratch files in the task directory (default: ${params.saveIntermeds})
    --help                  Show this help message and exit

Options for nucleotide input:
    --outgroupId STRING     Outgroup sequence ID (default: ${params.outgroupId}).
                            Specify outgroup sequence ID in the alignment for rooting the tree
    --aligned BOOL          Input sequences are pre-aligned (default: ${params.aligned})

Options for protein input:
    --db PATH               BLAST database path (required for protein input)
    --taxdump DIR           Taxdump directory path (required for protein input)
                            TODO integrate to the container
    --speciesName STRING    Override species name. Useful when you work with proteins 
                            from single species
    --maxHits NUM           Maximum tblastn hits per query (default: ${params.maxHits})
    --minIdentSpecies NUM   Minimum percent identity for species BLAST hits (default: ${params.minIdentSpecies})
    --minCovSpecies NUM     Minimum query coverage for species BLAST hits (default: ${params.minCovSpecies})
    --minIdentOutgroup NUM  Minimum percent identity for the outgroup BLAST hit (default: ${params.minIdentOutgroup})
    --minCovOutgroup NUM    Minimum query coverage for the outgroup BLAST hit (default: ${params.minCovOutgroup})
    
Options for MSA & Phylogeny:
    --msaMode STRING        MSA mode: auto, macse, mafft_macse, mafft (default: ${params.msaMode})
    --maxGapSeq NUM         Drop sequences whose gap fraction is above this value (default: ${params.maxGapSeq})
    --maxGapSite NUM        Drop alignment columns whose gap fraction is above this value (default: ${params.maxGapSite})
    --minSeqs NUM           Minimum number of sequences to proceed phylogenetic inference (default: ${params.minSeqs})
    --minMuts NUM           Minimum reconstructed mutations to derive a spectrum (default: ${params.minMuts})
    --treefile FILE         Input tree file (optional; default: build tree de novo)
    --model STRING          IQ-TREE substitution model (default: ${params.model})
    --modelAsr STRING       ASR substitution model (default: ${params.modelAsr})
    --treeShrink BOOL       Prune long branches with TreeShrink (default: ${params.treeShrink})
    --treeShrinkQuantile NUM  TreeShrink branch-length quantile (default: ${params.treeShrinkQuantile})
    --outgroupTopN NUM      Keep the outgroup when its branch is among this many longest branches (default: ${params.outgroupTopN})

Options for Mutation Extraction:
    --rateCutoff NUM        Drop sites in a rate category above this value (default: ${params.rateCutoff}; 0 keeps every site)
    --proba BOOL            Weight mutations by ancestral-state probability (default: ${params.proba})
    --minProba NUM          Minimum ancestral-state probability (default: ${params.minProba})
    --phyloCoef BOOL        Downweight mutations on deep branches (default: ${params.phyloCoef})

Options for Mutation Spectra Derivation:
    --plot BOOL             Generate barcharts of mutation spectra (default: ${params.plot})
    --internalBranches BOOL Also derive spectra for internal branches (default: ${params.internalBranches})
    --terminalBranches BOOL Also derive spectra for terminal branches (default: ${params.terminalBranches})
    --perBranch BOOL        Also derive one spectrum per branch (default: ${params.perBranch})
    --minMuts192 NUM        Minimum observations for each 192-class context (default: ${params.minMuts192})
""".stripIndent()
    )
}

// --inputType is one of protein, cds, noncds. Older spellings are rejected
// here so the rest of the workflow compares a single name.
def resolveInputType(raw) {
    def aliases = [
        'prot': 'protein',
        'CDS': 'cds',
        'nucleotide_coding': 'cds',
        'NONCDS': 'noncds',
        'nucleotide_noncoding': 'noncds',
    ]
    if (raw in ['protein', 'cds', 'noncds']) {
        return raw
    }
    def replacement = aliases[raw]
    if (replacement) {
        log.error("Input type '${raw}' is no longer accepted. Use '${replacement}'.")
    }
    else {
        log.error("Invalid input type '${raw}'. Set --inputType to 'protein', 'cds', or 'noncds'.")
    }
    System.exit(1)
}

def checkThresholds(params) {
    def fraction = [
        minCovSpecies: params.minCovSpecies,
        minCovOutgroup: params.minCovOutgroup,
        maxGapSeq: params.maxGapSeq,
        maxGapSite: params.maxGapSite,
        minProba: params.minProba,
        treeShrinkQuantile: params.treeShrinkQuantile,
    ]
    fraction.each { name, value ->
        def number = value.toString().toDouble()
        if (number < 0 || number > 1) {
            log.error("--${name} must be between 0 and 1 (got ${value}).")
            System.exit(1)
        }
    }
    def percent = [
        minIdentSpecies: params.minIdentSpecies,
        minIdentOutgroup: params.minIdentOutgroup,
    ]
    percent.each { name, value ->
        def number = value.toString().toDouble()
        if (number < 0 || number > 100) {
            log.error("--${name} is a percent and must be between 0 and 100 (got ${value}).")
            System.exit(1)
        }
    }
    def counts = [
        minMuts192: params.minMuts192,
        outgroupTopN: params.outgroupTopN,
        minMuts: params.minMuts,
    ]
    counts.each { name, value ->
        def number = value.toString().toDouble()
        if (number < 1 || number != Math.rint(number)) {
            log.error("--${name} must be an integer of at least 1 (got ${value}).")
            System.exit(1)
        }
    }
}


workflow nemuCore {
    take:
    nucl_multi_fasta
    gencode
    min_seqs
    aligned
    msa_mode
    model
    model_asr
    treefile
    run_treeshrink
    proba_arg
    uncertainty_coef
    cons_cat_cutoff
    plot
    internal
    terminal
    branch_spectra

    main:
    ENCODE_AND_RMDUP(nucl_multi_fasta)

    // Filter Low Count
    seq_num_verified_ch = ENCODE_AND_RMDUP.out.filter { id, _seq, _enc_head, num_seqs ->
        if (num_seqs.toInteger() >= min_seqs) {
            return true
        }
        log.warn("SKIPPING ${id}: Count ${num_seqs} < ${min_seqs} (after ENCODE_AND_RMDUP)")
        return false
    }

    if (aligned == true) {
        msa_num_verified_ch = seq_num_verified_ch.map { id, fasta, _enc_head, _num_seqs ->
            [id, fasta]
        }
    }
    else {
        MSA(seq_num_verified_ch, gencode, msa_mode)

        msa_num_verified_ch = MSA.out
            .filter { id, _seq, _msa_log, num_seqs ->
                if (num_seqs.toInteger() >= min_seqs) {
                    return true
                }
                log.warn("SKIPPING ${id}: Count after MSA ${num_seqs} < ${min_seqs} (after MSA)")
                return false
            }
            .map { id, fasta, _msa_log, _num_seqs -> [id, fasta] }
    }

    // Build or use user-provided tree
    if (treefile && treefile != "") {
        if (file(treefile).exists()) {
            log.info("Using user-provided tree file: ${treefile}")
            tree_ch = INCLUDE_USER_TREE(msa_num_verified_ch, treefile)
        }
        else {
            log.warn("User-provided tree file '${treefile}' does not exist. Ignoring and building tree de novo.")
            tree_ch = BUILD_TREE(msa_num_verified_ch, model, run_treeshrink)
        }
    }
    else {
        tree_ch = BUILD_TREE(msa_num_verified_ch, model, run_treeshrink)
    }

    ASR(tree_ch, model_asr)

    // make channel with tree from ASR and nodes mapping from ENCODE_AND_RMDUP for drawing
    just_tree_ch = ASR.out
        .map { id, _seq, tree, _anc_state, _rates -> [id, tree] }
        .join(seq_num_verified_ch.map { id, _seq, enc_head, _num_seqs -> [id, enc_head] })
    DRAW_TREE(just_tree_ch)

    MUT_EXTRACTION(
        ASR.out,
        gencode,
        proba_arg,
        uncertainty_coef,
        cons_cat_cutoff,
    )

    // Filter runs with too few reconstructed mutations (file size is not a mutation count)
    mut = MUT_EXTRACTION.out.mutations.filter { id, obs, _exp ->
        def nmuts = 0
        if (obs && obs.exists() && obs.size() > 0) {
            nmuts = Math.max(0, obs.countLines() - 1)
        }
        if (nmuts >= params.minMuts) {
            return true
        }
        if (nmuts > 0) {
            log.warn("SKIPPING ${id}: Only ${nmuts} mutations reconstructed (minMuts=${params.minMuts}). (after MUT_EXTRACTION)")
        }
        else {
            log.warn("SKIPPING ${id}: No mutations reconstructed. (after MUT_EXTRACTION)")
        }
        return false
    }
    DERIVE_SPECTRA(mut, plot, internal, terminal, branch_spectra, proba_arg)

    emit:
    syn_spectrum = DERIVE_SPECTRA.out.syn_spectrum
    syn192_spectrum = DERIVE_SPECTRA.out.syn192_spectrum
    encoded_headers = seq_num_verified_ch // encoded sequences after rmdp
    msa_tree = ASR.out
    tree_images = DRAW_TREE.out
    mutation_logs = MUT_EXTRACTION.out.logs
    mutation_data = MUT_EXTRACTION.out.mutations
    spectra_data = DERIVE_SPECTRA.out.spectra_data
    spectra_plots = DERIVE_SPECTRA.out.spectra_plots
}

workflow blastHead {
    take:
    input_fasta
    species_name
    taxdump
    db
    max_target_seqs
    gencode

    main:
    def seq_counter = 0
    raw_sequences = channel.fromPath(input_fasta)
        .splitFasta(record: [id: true, header: true, seqString: true])
        .filter { record ->
            def seq = record.seqString.toUpperCase()
            if (seq.length() < 30) {
                log.warn("SKIPPING ${record.id}: Sequence too short (${seq.length()}). (in blastHead)")
                return false
            }
            if (seq =~ /[EFILPQZ]/) {
                return true
            }
            def dna_count = seq.count('A') + seq.count('C') + seq.count('G') + seq.count('T') + seq.count('N')
            if ((dna_count / seq.length()) > 0.95) {
                log.warn("SKIPPING ${record.id}: Looks like DNA. (in blastHead)")
                return false
            }
            return true
        }
        .map { record ->
            def count = ++seq_counter
            def clean_original_id = record.id.split()[0].replaceAll(/[^a-zA-Z0-9\.]/, '_')
            // parse species name from header if not provided by user
            // species name patterns: ">ID gene name [species name]"
            def species = species_name
            if (!species_name) {
                def sp_match = record.header =~ /\[([^\]]+)\]/
                if (sp_match) {
                    species = sp_match[0][1]
                }
                else {
                    log.warn("SKIPPING ${record.id}: Species name not found in header. It must be provided in square brackets [Species name]. (in blastHead)")
                    species = "unknown_species"
                }
            }
            def species_cleaned = species.replaceAll(/[^a-zA-Z0-9\_\-]/, '_')
            def unique_id = "${count}__${clean_original_id}__${species_cleaned}"
            [unique_id, species, record.seqString]
        }
        .filter { _id, species, _seq ->
            return species != "unknown_species"
        }

    // show parsed sequences
    if (params.verbose) {
        raw_sequences.view { id, species, seq ->
            "Parsed sequence: ${id}, species: ${species}, length: ${seq.length()}"
        }
    }

    species_lst = raw_sequences
        .map { _id, species, _seq -> [species] }
        .unique()
        .flatten()
        .collectFile(name: 'species_lst.txt', newLine: true, sort: true)

    if (params.verbose) {
        species_lst.subscribe { file ->
            println("Parsed species names are saved to file: ${file}\n\n")
        }
    }

    PREPARE_TAXONOMY(species_lst, taxdump)
    parsed_taxonomy = PREPARE_TAXONOMY.out.first()

    TBLASTN(raw_sequences, db, parsed_taxonomy, gencode, max_target_seqs)
    records = TBLASTN.out.filter { id, rec_sp, _rec_rel ->
        if (rec_sp.size() > 0) {
            return true
        }
        log.warn("SKIPPING ${id}: Species records not found. (after TBLASTN)")
        return false
    }
    FILTER_AND_EXPORT(records, db)

    // Filter missing sequences
    fasta = FILTER_AND_EXPORT.out.seqs.filter { id, fasta, outgrp_id ->
        if (outgrp_id == '') {
            log.warn("Outgroup not found for ${id}. Continue anyway.")
        }
        if (fasta != null && fasta.size() > 0) {
            return true
        }
        log.warn("SKIPPING ${id}: No sequences found. (after FILTER_AND_EXPORT)")
        return false
    }

    emit:
    nuc_multifasta = fasta
    taxonomy = parsed_taxonomy
}

workflow {

    main:
    NEMU_VERSION = "2.1.0"

    // help message
    if (params.help) {
        printHelpMessage(NEMU_VERSION, params)
        System.exit(0)
    }

    def inputType = resolveInputType(params.inputType)
    checkThresholds(params)

    // Dependency Checks
    def reqs = ["seqkit", "taxonkit", "tblastn", "blastdbcmd", "mafft", "macse", "goalign", "python3", "java", "run_treeshrink.py", "nw_reroot", "nw_distance", "nw_prune", "iqtree2", "jq", "collect_mutations.py", "calculate_mutspec.py"]

    reqs.each { dep ->
        if (!commandExists(dep)) {
            log.error("Required dependency '${dep}' not found in PATH.")
            System.exit(1)
        }
    }

    if (inputType == "protein") {

        log.info(
            """\
            N E M U   P I P E L I N E  ${NEMU_VERSION}
            ================================
            input type   : ${inputType}
            input file   : ${params.input}
            blast db     : ${params.db}
            taxdump      : ${params.taxdump}
            max hits     : ${params.maxHits}
            gencode      : ${params.gencode}
            MSA mode     : ${params.msaMode}
            IQ-TREE model: ${params.model}
            ASR model    : ${params.modelAsr}
            Threads      : ${params.threads}
            """.stripIndent()
        )

        if (!params.input) {
            log.error("Input file path is empty or does not exist.")
            System.exit(1)
        }
        def db_ok = params.db && (file("${params.db}.ndb").exists() || file("${params.db}.nin").exists())
        if (!file(params.input).exists()) {
            log.error("Input file path '${params.input}' is empty or does not exist.")
            System.exit(1)
        }
        if (!db_ok) {
            log.error("BLAST database path '${params.db}' is empty or does not exist (expected ${params.db}.ndb, .nin, or .nal).")
            System.exit(1)
        }
        if (!params.taxdump || !file(params.taxdump).exists()) {
            log.error("Taxdump directory path '${params.taxdump}' is empty or does not exist.")
            System.exit(1)
        }
        if (!params.msaMode || !(params.msaMode in ["auto", "macse", "mafft_macse", "mafft"])) {
            log.error("Invalid MSA mode specified. Set --msaMode to 'auto', 'macse', 'mafft_macse', or 'mafft'.")
            System.exit(1)
        }

        // Blast + Filter + Extract Nucleotide Sequences
        blastHead(
            params.input,
            params.speciesName,
            params.taxdump,
            params.db,
            params.maxHits,
            params.gencode,
        )

        nuc_multifasta = blastHead.out.nuc_multifasta
        parsed_taxonomy = blastHead.out.taxonomy
        treefile = ""
    }
    else {
        log.info(
            """\
        N E M U   P I P E L I N E  ${NEMU_VERSION}
        ================================
        input type   : ${inputType}
        input file   : ${params.input}
        gencode      : ${params.gencode}
        aligned      : ${params.aligned}
        MSA mode     : ${params.msaMode}
        IQ-TREE model: ${params.model}
        ASR model    : ${params.modelAsr}
        Threads      : ${params.threads}
        """.stripIndent()
        )

        treefile = params.treefile
        parsed_taxonomy = channel.empty()

        if (!params.input) {
            log.error("Input file is required. Set --input.")
            System.exit(1)
        }

        input_fasta = channel.fromPath(params.input, checkIfExists: true)
            .filter { fasta ->
                if (fasta.countFasta() >= params.minSeqs) {
                    return true
                }
                log.warn("Input file ${fasta.getName()} has less than ${params.minSeqs} sequences. SKIPPING. (during input validation)")
                return false
            }
        CHECK_INPUT_TYPE(input_fasta)
        input_fasta_nuc = CHECK_INPUT_TYPE.out
            .filter { fasta, type ->
                if (type == "DNA") {
                    return true
                }
                log.warn("Input file ${fasta.getName()} does not appear to be DNA sequences. SKIPPING. (after CHECK_INPUT_TYPE)")
                return false
            }
            .map { fasta, _type -> fasta }

        nuc_multifasta = input_fasta_nuc.map { fasta_file ->
            def name = fasta_file.getBaseName().replaceAll(/[^a-zA-Z0-9]/, '_')
            def outgroupId = params.outgroupId

            if (!fastaHasOutgroup(fasta_file, params.outgroupId)) {
                outgroupId = ""
                log.warn("Outgroup ID '${params.outgroupId}' not found in FASTA headers of ${name}. This may lead to incorrect rooting of the tree and inaccurate mutation spectra. Continue anyway.")
            }
            [name, fasta_file, outgroupId]
        }
    }

    // Protein input is unaligned nucleotides from BLAST, so alignment always runs.
    def aligned = inputType == "protein" ? false : params.aligned

    // Noncoding sequences have no reading frame, so codon-aware aligners do not apply.
    def effective_msa_mode = inputType == "noncds" ? "mafft" : params.msaMode
    if (effective_msa_mode != params.msaMode) {
        log.warn("Input type is 'noncds'; overriding --msaMode '${params.msaMode}' to 'mafft' (codon-aware modes are not supported for noncoding sequences).")
    }

    // NEMU Core Workflow: Alignment, Phylogeny, ASR, Mutation Extraction, Spectra Derivation
    nemuCore(
        nuc_multifasta,
        params.gencode,
        params.minSeqs,
        aligned,
        effective_msa_mode,
        params.model,
        params.modelAsr,
        treefile,
        params.treeShrink,
        params.proba,
        params.phyloCoef,
        params.rateCutoff,
        params.plot,
        params.internalBranches,
        params.terminalBranches,
        params.perBranch,
    )

    // generate readme
    // WRITE_README()

    // final outputs aggregation
    spectra_total = nemuCore.out.syn_spectrum.collectFile(
        name: 'spectra_total.tsv',
        keepHeader: true,
        skip: 1,
    )
    spectra_total_192 = nemuCore.out.syn192_spectrum.collectFile(
        name: 'spectra_total_192.tsv',
        keepHeader: true,
        skip: 1,
    )

    publish:
    parsed_taxonomy = parsed_taxonomy
    spectra_total = spectra_total
    spectra_total_192 = spectra_total_192
    spectra_data = nemuCore.out.spectra_data
    spectra_plots = nemuCore.out.spectra_plots
    mutation_logs = nemuCore.out.mutation_logs
    mutation_data = nemuCore.out.mutation_data
    encoded_headers = nemuCore.out.encoded_headers
    msa_tree = nemuCore.out.msa_tree
    tree_images = nemuCore.out.tree_images
}

output {
    spectra_total {
        mode 'copy'
    }
    spectra_total_192 {
        mode 'copy'
    }
    parsed_taxonomy {
        mode 'copy'
        enabled params.inputType == 'protein'
    }
    spectra_plots {
        path { sample -> "${sample[0]}/images/" }
    }
    tree_images {
        path { sample -> "${sample[0]}/images/" }
    }
    spectra_data {
        path { sample -> "${sample[0]}/" }
    }
    mutation_logs {
        path { sample -> "${sample[0]}/" }
    }
    mutation_data {
        path { sample -> "${sample[0]}/" }
    }
    encoded_headers {
        path { sample -> "${sample[0]}/" }
    }
    msa_tree {
        path { sample -> "${sample[0]}/" }
    }
}
