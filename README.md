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
                    --eventalign-out - | pigz > <eventalign.tsv.gz>

    java -jar ~/sam2tsv.jar -R <transcriptome.fa> <call.bam> | gzip > <callbam.tsv.gz>
```
*Note: Please provide the transcriptome reference instead of the genomic reference.


## 3. Data preparation

Maps transcript IDs in Eventalign data to chromosomes using GTF annotations.
```
   python Eventalign_genome_anno.py \
       --input <eventalign.tsv.gz> \
       --gtf <gtf_file> \
       --output <eventalign.annotated.tsv.gz> \
       --header True \
       --threads 8 \
       --level 1 \
       --buffer 1024 \
       --progress 30

   gtfToGenePred <gtf_file> <gtf.annotation.GenePred>
```
Extract features for the 9-mers centered at DRACH motifs, as well as the features from two-base-pair flanking
```
    python Eventalign_extract_current_feature.py \
       --input <eventalign.annotated.tsv.gz> \
       --output <eventalign.features.tsv.gz> \
       --fasta <genome.fa> \
       --genepred <gtf.annotation.GenePred> \
       --cache 64 \
       --batch 4096
```
Converts per-base sam2tsv alignments into read-level records grouped by transcript.
```
    python Sam2tsv_to_sequence.py \
       --input <callbam.tsv.gz> \
       --output <sam2tsv_sequence.tsv.gz>
```

Combine the extracted signal features with the corresponding read sequences
```
    mkdir -p ./tmp

    python Eventalign_join_sequence.py \
       --signal <eventalign.features.tsv.gz> \
       --align <sam2tsv_sequence.tsv.gz> \
       --output <extra_info.tsv.gz> \
       --tmpdir ./tmp \
       --cache 128 \
       --level 1
```   

## 4. m6A prediction
```
    python m6Aiso_predict.py \
        --model ./models/ \
        --code ./scripts/ \
        --input <extra_info.tsv.gz> \
        --multi True \
        --output <predict_results.tsv> \
        --expect 18 \
        --batch 1024 \
        --writers 2 \
        --device cuda:0 \
        --stats
```

The double cutoffs 0.9 and 0.1 are recommended. A sites within a read is considered as modified if its predicted modification probability exceeds 0.9, and it is considered as unmodified if the predicted modification probability is below 0.1.


# Getting help

We appreciate your feedback and questions! You can report any errors or suggestions related to m6Aiso-RNA004 as an issue on https://github.com/SYSU-Wang-LAB/m6Aiso-RNA004/issues.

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
