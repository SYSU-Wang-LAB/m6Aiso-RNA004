import gzip

def annotation_fileread(filename):
	"""
	#trans_id       chrom   strand  trans_start     trans_end       cds_start       cds_end exon_num        exon_start      exon_end gene_id gene_name       gene_type
	ENST00000456328.2       chr1    +       11869   14409   11869   14409   3       11869,12613,13221,      12227,12721,14409,       ENSG00000223972.5       DDX11L1 lncRNA
	ENST00000450305.2       chr1    +       12010   13670   12010   13670   6       12010,12179,12613,12975,13221,13453,    12057,12227,12697,13052,13374,13670,     ENSG00000223972.5       DDX11L1 transcribed_unprocessed_pseudogene
	"""
	f = open(filename,'r')
	outdict = {}
	for str_x in f:
		str_x = str_x.strip("\n")
		list_x = str_x.split("\t")
		############################
		if list_x[0] == "#trans_id":
			continue
		transcript_id = list_x[0]
		chrom = list_x[1]
		############################
		outdict[transcript_id] = chrom
	return outdict


def nanopolish_fileread(nanopolish_filename,transcript2chrom_dict,writefile,input_chrom,writeheader):
	"""
	contig  position        reference_kmer  read_name       strand  event_index     event_level_mean        event_stdv      event_length     model_kmer      model_mean      model_stdv      standardized_level      samples
	ENST00000457540.1       411     CCCATCTCA       c8791e0f-a594-4aa1-bba0-a4d1f2f9bdb0    t       0       -0.847438       0.0595169        0.0055  CCCATCTCA       -0.292761       inf     -1.14378        -0.759789,-0.925746,-0.846719,-0.838817,-0.823011,-0.767692,-0.87833,-0.894135,-0.909941,-0.815108,-0.830913,-0.846719,-0.886233,-0.902038,-0.862525,-0.767692,-0.830913,-0.870427,-0.680762,-0.902038,-0.909941,-0.894135
	ENST00000457540.1       410     CCCCATCTC       c8791e0f-a594-4aa1-bba0-a4d1f2f9bdb0    t       1       -0.385289       0.196478 0.009   CCCCATCTC       -0.412116       inf     -0.622167       -0.633346,-0.751887,-0.427876,-0.514806,-0.601735,-0.17499,0.0146748,-0.309336,-0.143379,-0.111768,-0.0880602,-0.0722553,-0.309336,-0.404168,-0.222406,-0.103866,-0.388363,-0.0248387,-0.167087,-0.67286,-0.617541,-0.491098,-0.427876,-0.514806,-0.427876,-0.491098,-0.443682,-0.412071,-0.499,-0.459487,-0.514806,-0.459487,-0.372557,-0.601735,-0.562222,-0.46739
	"""
	f = gzip.open(nanopolish_filename,'rb')
	for str_x in f:
		str_x = str_x.decode()
		str_x = str_x.strip("\n")
		list_x = str_x.split("\t")
		if list_x[0] == "contig":
			header = "\t".join(["chrom"] + list_x) + "\n"
			if writeheader == "True":
				writefile.write(header.encode())
			else:
				pass
			continue
		transcript_id = list_x[0]
		try:
			chrom = transcript2chrom_dict[transcript_id]
		except:
			continue
		if chrom == input_chrom:
			str2write = "\t".join([chrom] + list_x) + "\n"
			writefile.write(str2write.encode())
		else:
			pass

def args_make():
	import argparse
	parser = argparse.ArgumentParser(description='Filter eventalign file by chromosome and add chrom column.')
	parser.add_argument('--input_signal_filename', required=True, help="Input eventalign signal file")
	parser.add_argument('--chrom', required=True, help="Target chromosome to filter, e.g. chr1")
	parser.add_argument('--header', required=True, help="Write new header line if output file is empty")
	parser.add_argument('--annotation_filename', required=True, help="Transcript annotation table")
	parser.add_argument('--output_signal_filename', required=True, help="Output filtered signal file", default=0)
	args = parser.parse_args()
	return args



if __name__=="__main__":
	import sys
	chrom_list = [
	"chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9",
	"chr10","chr12","chr13","chr14","chr15","chr16","chr17","chr18",
	"chr19","chr20","chr22","chrX","chrY","chrM"
	]
	############################
	args = args_make()
	input_signal_filename = args.input_signal_filename
	input_chrom = args.chrom
	header = args.header
	output_signal_filename = args.output_signal_filename
	annotation_filename = args.annotation_filename
	############################
	writefile = gzip.open(output_signal_filename,'ab')
	############################
 
 
	transcript2chrom_dict = annotation_fileread(filename=annotation_filename)
	nanopolish_fileread(
		nanopolish_filename=input_signal_filename,
		transcript2chrom_dict=transcript2chrom_dict,
		writefile=writefile,
		input_chrom=input_chrom,
		writeheader="True"
		)