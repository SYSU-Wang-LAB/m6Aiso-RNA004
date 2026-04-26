
import os
import time
import gzip
import torch
import torch.nn as nn
import torch.nn.functional as F
import numpy as np
import torch.utils
import torch.backends.cudnn as cudnn
###########################
from threading import Thread
from torch.utils.data import Dataset,DataLoader
from torch.autograd import Variable
from sklearn.mixture import GaussianMixture
###########################
from utils.dataload_for_model_using import using_sitename_to_value_dict_make
from utils.dataload_for_model_using import using_dataload_by_give_sitename
#from models.ResNet import multi_modification_Net



class Model_Using():
	def __init__(self,use_signal_filename,predict_storage_filename,model_path_filename,multi_model_or_not):
		############################################
		self.use_signal_filename = use_signal_filename
		self.batch_size = 256
		#self.use_dataloader = dataloader
		#self.use_id2sitename_dict = use_id2sitename_dict
		self.predict_storage_file = open(predict_storage_filename,'a')

		if multi_model_or_not == "True":
			self.use_model_list = self.multi_model_load(model_path_filename=model_path_filename)
		else:
			self.use_model_list = self.single_model_load(model_path_filename=model_path_filename)
		############################################

	def multi_model_load(self,model_path_filename):
		f = open(model_path_filename,'r')
		use_model_list = []
		for str_x in f:
			str_x = str_x.strip("\n")
			tmp_model_path = str_x
			print(str_x)
			model_loaded = torch.load(tmp_model_path)
			model_loaded.eval()
			use_model_list.append(model_loaded)
		return use_model_list

	def single_model_load(self,model_path_filename):
		use_model_list = []
		tmp_model_path = model_path_filename
		#print(str_x)
		model_loaded = torch.load(tmp_model_path)
		model_loaded.eval()
		use_model_list.append(model_loaded)
		return use_model_list

	def pred(self,using_sequence_tensor,using_signal_tensor,using_id_tensor,use_id2sitename_dict):
		using_id_list = using_id_tensor.tolist()
		using_sitename_list = [use_id2sitename_dict[idx] for idx in using_id_list]
		using_value_list = []
		for model in self.use_model_list:
			y_pred_labels = model(
				sequence_batch=using_sequence_tensor,
				signal_batch=using_signal_tensor
				)
			predict_value_list = y_pred_labels.tolist()
			Predict_value_list = [",".join([str(v) for v in x]) for x in predict_value_list]
			using_value_list.append(Predict_value_list)
		return using_value_list,using_sitename_list

	def write(self,using_value_list,using_sitename_list):
		for i in range(len(using_sitename_list)):
			sitename_i = using_sitename_list[i]
			valuelist_i = [x[i] for x in using_value_list]
			str2write = "\t".join([sitename_i] + valuelist_i) + "\n"
			self.predict_storage_file.write(str2write)

	def using(self,biggest_lines,index_dict,end_or_not):
		using_signal_file = gzip.open(self.use_signal_filename,'rb')
		while end_or_not == False:
			use_name2sequence_dict,use_name2signal_dict,use_sitename_list,using_signal_file,index_dict,end_or_not = using_sitename_to_value_dict_make(
				using_signal_file=using_signal_file,
				biggest_lines=biggest_lines,
				index_dict=index_dict
				)
			use_dataloader,use_id2sitename_dict = using_dataload_by_give_sitename(
				use_name2sequence_dict,
				use_name2signal_dict,
				use_sitename_list
				)
			########################################################################
			dataLoader = DataLoader(dataset=use_dataloader,batch_size=self.batch_size,shuffle=False,drop_last=False)
			for step,(using_sequence_tensor,using_signal_tensor,using_id_tensor) in enumerate(dataLoader):
				using_sequence_tensor = using_sequence_tensor.transpose(2,1)
				using_signal_tensor = using_signal_tensor.transpose(2,1)
				using_sequence_tensor = Variable(using_sequence_tensor,requires_grad=False).cuda()
				using_signal_tensor = Variable(using_signal_tensor,requires_grad=False).cuda()
				using_value_list,using_sitename_list = self.pred(
					using_sequence_tensor = using_sequence_tensor,
					using_signal_tensor = using_signal_tensor,
					using_id_tensor = using_id_tensor,
					use_id2sitename_dict = use_id2sitename_dict
					)
				self.write(
					using_value_list=using_value_list,
					using_sitename_list=using_sitename_list
					)

def args_make():
	import argparse
	parser = argparse.ArgumentParser(description='m6A peak quality control by motif and miCLIP dataset overlap')
	parser.add_argument('--model_path', required=True, help="model path for using")
	parser.add_argument('--use_filename', required=True, help="use filename")
	parser.add_argument('--multi_model', required=True, help="multi_model_or_not",default=False)
	parser.add_argument('--pred_result_filename', required=True, help="result table")
	args = parser.parse_args()
	return args

def main():
	args = args_make()
	model_path = args.model_path
	multi_model_or_not = args.multi_model
	use_filename = args.use_filename
	pred_result_filename = args.pred_result_filename
	MU = Model_Using(
		use_signal_filename=use_filename,
		predict_storage_filename=pred_result_filename,
		model_path_filename=model_path,
		multi_model_or_not=multi_model_or_not
		)
	MU.using(
		biggest_lines=256000,
		index_dict={},
		end_or_not=False
		)

if __name__ == "__main__":
	import sys
	main()



