version 1.0

import "../Tasks/task_bvbrc.wdl" as bvbrc


workflow amr_analysis   {
    meta {
        author: "Daniella Matute"
        email: "dmatute@jcvi.org"
        description: "Run Analysis on a SINGLE Assembly."
    }

    parameter_meta {
        description: "Analysis of genome, AMR focused."
    }
    input {
        File amr
        File quality
        File genome

    }

     #BVBRC docker and build task to send assembly and conduct genome analysis & annotation
    call bvbrc.run_BVBRC_transform_AMR_results  {
        input:
             amr_file = amr,
             quality_file = quality,
             genome_file = genome
             }





    output {
       File bvbrc_annot_transformed_amrhits = run_BVBRC_annotation_analysis.bvbrc_annot_transformed_amrhits
            }

}
