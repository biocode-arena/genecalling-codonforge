# Design card: codonforge (genecalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pyrodigal-gv | 0.000 | 0.000 |
| metagenemark2 | 0.662 | 0.611 |
| pyrodigal-meta | 0.842 | 0.778 |
| pyrodigal | 0.801 | 0.875 |
| fraggenescan | 0.286 | 0.222 |
| prodigal | 0.734 | 0.792 |
| phanotate | 0.370 | 0.333 |
| glimmer3 | 0.543 | 0.458 |
| balrog | 0.366 | 0.375 |

pyrodigal explains the largest share of this tool's components alone (0.875).

## Outside the library

RUS is 0.042: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 4 unmapped items as explained gives RUS 0.042; counting them as unexplained gives 0.192.

The reference tools score 0.000 to 0.500 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pyrodigal-gv 0.000, metagenemark2 0.056, pyrodigal-meta 0.000, pyrodigal 0.000, fraggenescan 0.000, prodigal 0.000, phanotate 0.333, glimmer3 0.250, balrog 0.500. Each reference is scored against the other 8 references and this tool against all 9, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.042, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| translation_initiation | `translation_initiation/upstream_motif_models/learned_motif_matrix_with_spacer/unlisted` | published_in_field | GeneMarkS derives a position weight matrix for the RBS with a Gibbs sampler (the sampler itself is from Lawrence and colleagues, title only checked), GeneMarkS-2 runs GibbsL to get a frequency matrix and a spacer length distribution, Glimmer3 refines an ELPH weight matrix from predicted upstream regions, and MetaGeneAnnotator learns species-specific RBS models (abstract). | src/genecaller.cpp:964-964; src/genecaller.cpp:1034-1073; src/genecaller.cpp:1094-1101; src/genecaller.cpp:1118-1119; src/genecaller.cpp:1048-1055; src/genecaller.cpp:1055-1055 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| model_training | One-pass input seed selection ranks long ORFs and accepts bounded overlap with already occupied bases; at high GC it additionally fits a third-position-GC-prioritized seed ordering, with lower-priority ORFs still eligible. | no family/method fits: long_orf_training_set explicitly requires non-overlapping seeds, whereas executed code permits overlap; its composition_filtered variant requires amino-acid entropy-distance screening, not GC-phase prioritization. gc_frame_bootstrap requires a preliminary GC coding score and DP selection, neither of which selects these seeds. An unlisted variant cannot relax a method-level requirement. |
| model_training | Automatically detected mixed input is divided into overlapping GC windows, each of which receives input-trained models, with pooled training used if no window qualifies. | no family/method fits: there is no method for initial overlapping composition-window training. cluster_then_retrain describes grouping fragments by likely source organism and retraining within groups, whereas this path fits GC-window models before assignment and skips assignment-based retraining by default; pretrained library methods require offline fixed parameters. GC eligibility and score-based model choice are mapped separately. |
| gene_selection | For small nonmixed inputs, the caller boosts sufficiently long retained candidates with little overlap against the first prediction's union coverage and reruns global dynamic programming. | no family/method fits: coverage-conditioned rescue reweighting is not a greedy accept/reject pass, an adjacent-gene spacing score, statistical significance ranking or auxiliary homology rescue. The repeated ORF-chain DP is already mapped once; this entry records the distinct coverage-based reweighting. |
| gene_selection | If normal C++ prediction yields no genes anywhere in the input, the caller emits one longest standard-stop-bounded frame segment, allowing a contig-ending segment without an initiation codon. | no family/method fits: this automatic empty-prediction branch selects a longest segment without normal candidate scoring or overlap resolution. It is not the ontology's scored-ORF greedy resolution, DP, significance ranking or start-codon-based enumeration. |

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 203 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 2992184645c8.
- Reference library: genecalling_sota_v1 (pyrodigal-gv, metagenemark2, pyrodigal-meta, pyrodigal, fraggenescan, prodigal, phanotate, glimmer3, balrog).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
