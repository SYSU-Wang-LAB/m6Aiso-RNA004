# m6Aiso-RNA004

m6Aiso-RNA004 is a convolutional neural network (CNN)-based model developed for detecting m6A modifications from nanopore direct RNA sequencing data generated using the SQK-RNA004 kit. The model leverages endogenously labeled m6A signals within a semi-supervised learning framework to improve detection accuracy.

For the version of m6Aiso designed for the RNA002 kit, please refer to: https://github.com/SYSU-Wang-LAB/m6Aiso.


# Running m6Aiso-RNA004

## Requirements

1. pytorch v1.13.0+cu116
2. Dorado v1.4.0
3. uncalled4 v4.1.0
4. Python v3.7
5. numpy v1.20.1
6. sklearn v0.24.1
7. pandas v1.2.4

## Installation
m6Aiso-RNA004 requires Python 3.7 or later and is designed to be executed directly from the command line using Python scripts.


## 1. Basecalling (skip if Pod5 files are already basecalled)
The Pod5 files were basecalling by Dorado tools.
```   
    dorado basecaller <model> <Pod5_dir> 
                    --emit-moves
                    --emit-sam
                    --mm2-opts "-k 15 -w 10 --secondary=no"
                    -x cuda:0 
                    --reference <transcriptome.fa> > <call.bam>
```              

## 2. Eventalign alignment with uncalled
m6Aiso-RNA004 builds on the output of the uncalled4 align function, which segments continuous ionic current signals from each read into 9-mer events and assigns corresponding transcriptome coordinates. In addition, m6Aiso-RNA004 requires TSV-formatted input files converted from SAM/BAM alignment files.
```
    uncalled4 align 
                    --ref <transcriptome.fa>
                    --reads <Pod5_dir>
                    --enentalign-flags print-read-names,samples
                    --kmer-shift 5
                    --tsv-cols tw.current,dtw.current_sd,dtw.dwell
                    --bam-in <call.bam>
                    --eventalign-out - | pigz > <eventalign.tsv.gzip>

    java -jar ~/sam2tsv.jar -R <transcriptome.fa> <call.bam> | gzip > <callbam.tsv.gz>
```
*Note: Please provide the transcriptome reference instead of the genomic reference.


## 3. Data preparation
To avoid memory overflow, split the eventalign and TSV files by chromosome
```
    # Split the large eventalign files
    for chr in chr{1..22} chrX chrY chrM; do
        python ./Eventalign_split_by_chrom.py
            --input_signal_filename <eventalign.tsv.gz>
            --chrom "$chr"
            --header True
            --output_signal_filename <eventalign.${chr}.tsv.gz>
    done


    # Extract features for the 9-mers centered at DRACH motifs, as well as the features from two-base-pair flanking
    for chr in chr{1..22} chrX chrY chrM; do
        python ./Eventalign_to_signal.py
            --event_filename <eventalign.${chr}.tsv.gz>
            --signal_filename <eventalign.${chr}.extend.tsv.gz>
            --fasta_filename <genome.fa>
            --gtf_filename <annotation.GenePred>
            --signal_extend_length 2
            --sample_select_length 5
    done

    #  Split the TSV alignment file by chromosome
    for chr in chr{1..22} chrX chrY chrM; do
        python ./bam_convert_to_sequence.py
            --bam_filename <callbam.tsv.gz>
            --bam_convert_filename <callbam.${chr}.tsv.gz>
            --annotation_filename <annotation.table>
    done

    # Combine the extracted signal features with the corresponding read sequences
    for chr in chr{1..22} chrX chrY chrM; do
        python ./Eventalign_to_sequence.py
            --signal_filename <eventalign.${chr}.extend.tsv.gz>
            --bam_convert_filename <callbam.${chr}.tsv.gz>
            --output_filename <extra_info.${chr}.gz
    done
```   

The <annotation.table> contains 11 columns, formatted as follows:
| trans_id | chrom | strand | trans_start | trans_end | cds_start | cds_end | exon_num | exon_start | exon_end | gene_id | gene_name | gene_type |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: | :--- | :--- | :--- | :--- | :--- |
| ENST00000456328.2 | chr1 | + | 11869 | 14409 | 11869 | 14409 | 3 | 11869,12613,13221 | 12227,12721,14409 | ENSG00000223972.5 | DDX11L1 | lncRNA |
| ENST00000450305.2 | chr1 | + | 12010 | 13670 | 12010 | 13670 | 6 | 12010,12179,12613,12975,13221,13453 | 12057,12227,12697,13052,13374,13670 | ENSG00000223972.5 | DDX11L1 | transcribed_unprocessed_pseudogene |

The <annotation.GenePred> contaiins 10 columns, formatted as follows:
| trans_id | chrom | strand | trans_start | trans_end | cds_start | cds_end | exon_num | exon_start | exon_end |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: | :--- | :--- |
| ENST00000456328.2 | chr1 | + | 11868 | 14409 | 14409 | 14409 | 3 | 11868,12612,13220 | 12227,12721,14409 |
| ENST00000450305.2 | chr1 | + | 12009 | 13670 | 13670 | 13670 | 6 | 12009,12178,12612,12974,13220,13452 | 12057,12227,12697,13052,13374,13670 |


## 4. m6A prediction
```
    python Multi_Modification_Using.py
        --model_path ./model/   
        --signal_filename <extra_info.chr${$chr}.gz
        --pred_result_filename <molecular_m6A_prob.txt>
```

The double cutoffs 0.9 and 0.1 are recommended. A sites within a read is considered as modified if its predicted modification probability exceeds 0.9, and it is considered as unmodified if the predicted modification probability is below 0.1.


# Getting help

We appreciate your feedback and questions! You can report any errors or suggestions related to m6Aiso-RNA004 as an issue on [github](https://github.com/Jinkai-Wang-Lab-epitranscriptomics/m6Aiso-RNA004/issues).

# Contacts

Jinkai Wang: wangjk@mail.sysu.edu.cn
Wenbing Guo: guowb9@mail2.sysu.edu.cn
Zhijun Ren: renzhj7@mail.sysu.edu.cn

# Citing m6Aiso

If you use m6Aiso in your research, please cite:
"Wenbing Guo, Zhijun Ren, Xiang Huang, Jiayin Liu, Jingwen Shao, Xiaojun Ma, Chuanchuan Wei, Yixian Cun, Jialiang He, Jie Zhang, Zehong Wu, Yang Guo, Zijun Zhang, Zhengming Feng, Jianbo He, Jinkai Wang, Single-molecule m6A detection empowered by endogenous labeling unveils complexities across RNA isoforms, Molecular Cell, 2025 Mar 20;85(6):1233-1246.e7." (doi: "https://doi.org/10.1016/j.molcel.2025.01.014").


# Contributors

This package is developed and maintaned by Jinkai Wang, Wenbing Guo and [Zhijun Ren](https://github.com/ZJRen9). If you want to contribute, please leave an issue or submit a pull request. We appreciate contributions on bug fixes and potential new features. Thank you!

# License
m6Aiso-RNA004 is licensed under the terms of the MIT license.
