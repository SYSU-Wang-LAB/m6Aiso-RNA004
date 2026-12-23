import gzip
import numpy as np

def signal_data_read(file, using_start, using_end, biggest_lines=np.Inf, index_dict=None, target_motif=None, available_motif=None):
    name2sequence_dict = {}
    name2signal_dict = {}
    sitename_list = []

    lines = 0
    for str_x in file:
        str_x = str_x.decode()
        str_x = str_x.strip("\n")
        list_x = str_x.split("\t")
        if list_x[0] == "chrom":
            index_dict = dict(zip(list_x, range(len(list_x))))
            continue

        raw_genome_motif = list_x[index_dict['genome_motif']]
        motif5 = raw_genome_motif[4:9]

        if available_motif is not None:
            if motif5 not in available_motif:
                continue
        if target_motif is not None:
            if motif5 != target_motif:
                continue
        chrom = list_x[index_dict['chrom']]
        genomepos = list_x[index_dict['genome_position']]
        strand = list_x[index_dict['strand']]
        readname = list_x[index_dict['readname']]
        genome_motif = raw_genome_motif[2:11]
        up_and_down_sequecne = list_x[index_dict['up_and_down_sequecne']][2:11]
        base_calling_sequecne = list_x[index_dict['base_calling_sequecne']][2:11]

        sitename = ";".join([chrom, genomepos, strand, readname, genome_motif])
        mean = list_x[index_dict['mean']]
        stdv = list_x[index_dict['stdv']]
        length = list_x[index_dict['length']]
        skew = list_x[index_dict['skew']]
        kurtosis = list_x[index_dict['kurtosis']]
        median = list_x[index_dict['median']]
        quantile_25 = list_x[index_dict['quantile_25']]
        quantile_75 = list_x[index_dict['quantile_75']]
        value_max = list_x[index_dict['max']]
        value_min = list_x[index_dict['min']]

        genome_motif = sequence_abstract(genome_motif, using_start, using_end)
        up_and_down_sequecne = sequence_abstract(up_and_down_sequecne, using_start, using_end)
        base_calling_sequecne = sequence_abstract(base_calling_sequecne, using_start, using_end)
        genome_motif_coding = oneHot_encoding_sequence(genome_motif)
        base_calling_sequecne_coding = oneHot_encoding_sequence(base_calling_sequecne)

        mean = signal_abstract(mean, using_start, using_end)
        stdv = signal_abstract(stdv, using_start, using_end)
        length = signal_abstract(length, using_start, using_end)
        skew = signal_abstract(skew, using_start, using_end)
        kurtosis = signal_abstract(kurtosis, using_start, using_end)
        median = signal_abstract(median, using_start, using_end)
        quantile_25 = signal_abstract(quantile_25, using_start, using_end)
        quantile_75 = signal_abstract(quantile_75, using_start, using_end)
        value_max = signal_abstract(value_max, using_start, using_end)
        value_min = signal_abstract(value_min, using_start, using_end)

        signal_matrix = signal_covert_to_matrix(mean, stdv, length, skew, kurtosis, median, quantile_25, quantile_75, value_max, value_min)
        sequence_matrix = sequence_convert_to_matrix(oneHot_encoding_sequence(genome_motif), oneHot_encoding_sequence(base_calling_sequecne))

        name2sequence_dict[sitename] = sequence_matrix
        name2signal_dict[sitename] = signal_matrix
        sitename_list.append(sitename)

        lines += 1
        if lines >= biggest_lines:
            return (name2sequence_dict, name2signal_dict, sitename_list, file, index_dict, False)

    return (name2sequence_dict, name2signal_dict, sitename_list, file, index_dict, True)


def signal_data_read_fast(file, using_start, using_end, biggest_lines=np.Inf, index_dict=None, target_motif=None, available_motif=None):
    return signal_data_read(
        file=file,
        using_start=using_start,
        using_end=using_end,
        biggest_lines=biggest_lines,
        index_dict=index_dict,
        target_motif=target_motif,
        available_motif=available_motif)
 

def sitename_to_label_dictmake(filename):
    f = gzip.open(filename,'rb')
    sitename2label_dict={}
    sitename_list=[]

    for str_x in f:
        str_x=str_x.decode()
        str_x=str_x.strip("\n")
        list_x=str_x.split("\t")
        sitename=list_x[0]
        value=[float(x) for x in list_x[1:]]
        sitename2label_dict[sitename]=value
        sitename_list.append(sitename)
    return sitename2label_dict,sitename_list


def sitename_id_make(sitename_list):
    out_id2sitename_dict={}
    out_id_list=[]

    for i,s in enumerate(sitename_list):
        out_id2sitename_dict[i]=s
        out_id_list.append(i)
    return out_id2sitename_dict,out_id_list


def signal_covert_to_matrix(mean_list, stdv_list, dtime_list, skew_list, kurtosis_list, median_list, quantile_25_list, quantile_75_list, value_max_list, value_min_list):
    out=[]

    for i in range(len(mean_list)):
        out.append([
                mean_list[i],
                stdv_list[i],
                dtime_list[i],
                skew_list[i],
                kurtosis_list[i],
                value_min_list[i],
                quantile_25_list[i],
                median_list[i],
                quantile_75_list[i],
                value_max_list[i]])
    return out


def sequence_abstract(sequence, using_start, using_end):
    tmp_start=using_start
    tmp_end=len(sequence)-((len(sequence)-5+1) - using_end)
    return sequence[tmp_start:tmp_end]


def signal_abstract(signal, using_start, using_end):
    signal_list=[float(x) for x in signal.split("|")]
    return signal_list[using_start:using_end]


def oneHot_encoding_sequence(sequence):
    out=[]
    for base in sequence:
        if base=="A":
            out.append([1.,0.,0.,0.,0.])
        elif base=="T":
            out.append([0.,1.,0.,0.,0.])
        elif base=="C":
            out.append([0.,0.,1.,0.,0.])
        elif base=="G":
            out.append([0.,0.,0.,1.,0.])
        elif base==".":
            out.append([0.,0.,0.,0.,1.])
        elif base in ["N","*"]:
            out.append([0.25,0.25,0.25,0.25,0.25])
        else:
            raise Exception("Unknown base:"+base)
    return out


def sequence_convert_to_matrix(coding_sequence_1, coding_sequence_2):
    out=[]
    for i in range(len(coding_sequence_1)):
        out.append(coding_sequence_1[i] + coding_sequence_2[i])
    return out


if __name__=="__main__":
    import sys
    signal_data_read(file=sys.argv[1], using_start=1, using_end=4)
