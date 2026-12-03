include { run_SplitIntervals_GATK; run_MergeVcfs_GATK } from './mutect2-processes'
include { convert_IntervalListToBed_GATK; call_sSNV_DeepSomatic } from './deepsomatic-processes'
include { filter_VCF_BCFtools; split_VCF_BCFtools; generate_sha512sum } from './common'
include { compress_index_VCF } from '../external/pipeline-Nextflow-module/modules/common/index_VCF_tabix/main.nf'

workflow deepsomatic {
    take:
    META
    tumor_bam
    tumor_index
    normal_bam
    normal_index

    main:
        if (params.sample_mode == 'tumor_only' && params.deepsomatic_pon_filtering == 'none') {
            log.warn("DeepSomatic's bundled panel of normals is GRCh38-only and `ncbi_build` is `${params.ncbi_build}`: running tumor-only without PON filtering. Set `deepsomatic_pon_vcf` to filter with a custom panel.")
        } else if (params.sample_mode != 'tumor_only' && !params.deepsomatic_pon_vcf.endsWith('/NO_FILE.vcf.gz')) {
            log.warn("`deepsomatic_pon_vcf` is only used for tumor-only samples; ignoring it for sample mode `${params.sample_mode}`.")
        }

        run_SplitIntervals_GATK(
            META,
            params.intersect_regions,
            params.intersect_regions_index,
            params.reference,
            params.reference_index,
            params.reference_dict
        )

        run_SplitIntervals_GATK.out.interval_list
            .flatten()
            .map{ interval_path ->
                [
                    file(interval_path).getName().replace('-scattered.interval_list', ''),
                    interval_path
                ]
            }
            .set{ interval_list_bed_input }

        convert_IntervalListToBed_GATK(
            META,
            interval_list_bed_input
        )


        call_sSNV_DeepSomatic(
            META,
            convert_IntervalListToBed_GATK.out.interval_bed,
            tumor_bam
                .combine(convert_IntervalListToBed_GATK.out.interval_bed)
                .map{ tumor_bam_combined -> tumor_bam_combined[0] },
            tumor_index
                .combine(convert_IntervalListToBed_GATK.out.interval_bed)
                .map{ tumor_index_combined -> tumor_index_combined[0] },
            normal_bam
                .combine(convert_IntervalListToBed_GATK.out.interval_bed)
                .map{ normal_bam_combined -> normal_bam_combined[0] },
            normal_index
                .combine(convert_IntervalListToBed_GATK.out.interval_bed)
                .map{ normal_index_combined -> normal_index_combined[0] },
            params.reference,
            params.reference_index,
            params.reference_dict,
            params.deepsomatic_pon_vcf,
            params.deepsomatic_pon_vcf_index
        )

        call_sSNV_DeepSomatic.out.vcf
            .filter{ raw_vcf_out -> (raw_vcf_out[2] != "0") } // Filter out empty VCFs
            .map{ filtered_vcf -> filtered_vcf[0] }
            .collect()
            .set{ deepsomatic_vcfs_for_merge }

        run_MergeVcfs_GATK(
            META,
            deepsomatic_vcfs_for_merge
        )

        run_MergeVcfs_GATK.out.unfiltered
            .map{ unfiltered_vcf -> ['all', unfiltered_vcf] }
            .set{ filtered_vcf_input }

        filter_VCF_BCFtools(
            META,
            filtered_vcf_input
        )

        split_VCF_BCFtools(
            META,
            filter_VCF_BCFtools.out.gzvcf.map{ filtered_vcf -> filtered_vcf[1] },
            ['snps', 'mnps', 'indels']
        )

        input_ch_compress_index = META.combine(split_VCF_BCFtools.out.gzvcf)
            .map{ it -> [
                it[0] + [
                    "output_dir": it[0].workflow_output_dir,
                    "log_output_dir": "${it[0].log_output_dir}/process-log/${it[0].log_dir_prefix}",
                    "id": it[1],
                    "variant_type": it[1]
                ],
                it[2]
            ] }

        if (params.save_unfiltered_vcfs) {
            input_ch_compress_index = input_ch_compress_index.mix(
                META.combine(run_MergeVcfs_GATK.out.unfiltered)
                    .map{ unfilt -> [
                        unfilt[0] + [
                            "output_dir": unfilt[0].workflow_output_dir,
                            "log_output_dir": "${unfilt[0].log_output_dir}/process-log/${unfilt[0].log_dir_prefix}",
                            "id": "unfiltered-merged",
                            "variant_type": "unfiltered-merged"
                        ],
                        unfilt[1]
                    ] }
            )
        }

        compress_index_VCF( input_ch_compress_index )

        indexed_vcfs = compress_index_VCF.out.index_out
            .map{ it -> [it[0].variant_type, it[1], it[2]] }

        indexed_vcfs
            .map{ indexed_out ->
                ["deepsomatic-${indexed_out[0]}-vcf", indexed_out[1]]
            }
            .mix(
                indexed_vcfs
                    .map{ index_file ->
                        ["deepsomatic-${index_file[0]}-index", index_file[2]]
                    }
            )
            .set{ files_for_checksum }

        generate_sha512sum(META, files_for_checksum)

    emit:
        gzvcf = indexed_vcfs
            .filter { it[0] == 'snps' }
            .map{ it -> ["${it[1]}"] }
        idx = indexed_vcfs
            .filter { it[0] == 'snps' }
            .map{ it -> ["${it[2]}"] }
}
