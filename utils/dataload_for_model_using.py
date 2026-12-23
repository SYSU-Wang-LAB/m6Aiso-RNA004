import torch
from torch.utils.data import Dataset
from .dataload_utils_for_bigdata import (signal_data_read, sitename_to_label_dictmake, sitename_id_make)


def using_sitename_to_value_dict_make(using_signal_file, biggest_lines, index_dict, target_motif=None, available_motif=None):

    (use_name2sequence_dict, use_name2signal_dict, use_sitename_list, file, index_dict, end_or_not) = signal_data_read(
        file=using_signal_file, 
        using_start=1, 
        using_end=4, 
        biggest_lines=biggest_lines, 
        index_dict=index_dict, target_motif=target_motif, 
        available_motif=available_motif)
    return (use_name2sequence_dict, use_name2signal_dict, use_sitename_list, file, index_dict, end_or_not)


def using_dataload_by_give_sitename(use_name2sequence_dict, use_name2signal_dict, use_sitename_list):
    use_id2sitename_dict, use_id_list = sitename_id_make(sitename_list=use_sitename_list)
    use_sequence_list = value_list_make(sitename_list=use_sitename_list, name2value_dict=use_name2sequence_dict)
    use_signal_list = value_list_make(sitename_list=use_sitename_list, name2value_dict=use_name2signal_dict)
    dataloader = Datamake_for_m6Aiso_model_using(data_feature_1=use_sequence_list, data_feature_2=use_signal_list, data_feature_3=use_id_list)
    return (dataloader, use_id2sitename_dict)


def value_list_make(sitename_list, name2value_dict):
    out_value_list=[]
    for sitename in sitename_list:
        out_value_list.append(name2value_dict[sitename])
    return out_value_list


class Datamake_for_m6Aiso_model_using(Dataset):
    def __init__(self, data_feature_1, data_feature_2, data_feature_3):
        self.len=len(data_feature_1)
        self.features_1=torch.tensor(data_feature_1, dtype=torch.float32)
        self.features_2=torch.tensor(data_feature_2, dtype=torch.float32)
        self.features_3=torch.tensor(data_feature_3, dtype=torch.int64)

    def __getitem__(self,index):
        return (self.features_1[index], self.features_2[index], self.features_3[index])

    def __len__(self):
        return self.len
