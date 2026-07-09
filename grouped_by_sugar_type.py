#import seaborn as sns
import shutil
from collections import Counter
import pandas as pd
import os, re ,sys
import ast
from pymol import cmd,stored
from tqdm import tqdm
import json
import statistics
from bs4 import BeautifulSoup

loc='/home/tm21372/Rosetta/workspace/sugar_protein_pair_dataset/3.5A_cutoff/pair_structure/'
loc='/home/tm21372/Rosetta/workspace/sugar_protein_pair_dataset/3.5A_cutoff/relaxed_pair_structure/batch_1/cst_fast/'

file_list=[]
for f in os.listdir(loc):
    if re.search('(.*)\.pdb', f):
        file_list.append(f)
count_file=len(file_list)

print(count_file, 'files for groupping')


file_sugar_type_list=[i.split('-')[3].split('`')[0] for i in file_list]
file_sugar_type_to_add_list=[[i.split('-')[3].split('`')[0],i] for i in file_list]

found_sugar_type_list=list(set(file_sugar_type_list))


count_dict=dict(Counter(file_sugar_type_list))
count_dict=dict(sorted(count_dict.items(), key=lambda item: item[1],reverse=1))

print(len(found_sugar_type_list), 'type of sugar found\n',count_dict)

with open(loc+'group_record.txt' ,'w') as count_record:
    os.chmod(loc+'group_record.txt', 0o777)
    for i in count_dict:
        count_record.write(i+'\t'+str(count_dict[i])+'\n')
    count_record.close()

for i in found_sugar_type_list:
    out_path=loc+i+'/'
    if os.path.exists(out_path) == False:
        os.mkdir(out_path)
    os.chmod(out_path, 0o777)

for i in tqdm(file_sugar_type_to_add_list):
    shutil.copyfile(loc+i[1],loc+i[0]+'/'+i[1])
    os.chmod(loc+i[0]+'/'+i[1], 0o777)
