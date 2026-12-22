//
// DNA-protein identity, fitted in the run: prepared input from a VCF and tables, person-grouped cross-validation with
// the held-out cuts, then the model on all persons. The result feeds the scoring step (SPIRITQC_DNAPROT).
//

include { SPIRITQC_DNAPROT_PREPARE } from '../../../modules/local/spiritqc/dnaprot_prepare/main'
include { SPIRITQC_DNAPROT_CV      } from '../../../modules/local/spiritqc/dnaprot_cv/main'
include { SPIRITQC_DNAPROT_FIT     } from '../../../modules/local/spiritqc/dnaprot_fit/main'

workflow DNAPROT_FIT {

    take:
    ch_inputs // channel: [ val(meta), path(vcf), path(site_gene), path(gene_z), path(peptide_z) or [], path(lof) or [], path(persons), path(proteomes) ]

    main:
    SPIRITQC_DNAPROT_PREPARE(ch_inputs)
    SPIRITQC_DNAPROT_CV(SPIRITQC_DNAPROT_PREPARE.out.prepared)
    SPIRITQC_DNAPROT_FIT(SPIRITQC_DNAPROT_PREPARE.out.prepared.join(SPIRITQC_DNAPROT_CV.out.cv))

    emit:
    prepared_model = SPIRITQC_DNAPROT_PREPARE.out.prepared.join(SPIRITQC_DNAPROT_FIT.out.model) // channel: [ val(meta), path(prepared), path(model) ]
    cv             = SPIRITQC_DNAPROT_CV.out.cv                                                  // channel: [ val(meta), path(cv) ] (pair scores, tables, thresholds.json)
}
