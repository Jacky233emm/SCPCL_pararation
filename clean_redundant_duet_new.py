import os,re,pymol,shutil,sys
from pymol import cmd,stored
from difflib import SequenceMatcher
import subprocess
#import seaborn as sns
import pandas as pd
import os, re ,sys,ast
from pymol import cmd,stored
from tqdm import tqdm
import json
import statistics
from bs4 import BeautifulSoup
from collections import Counter
from argparse import ArgumentParser, Namespace
import glob


def similar(a, b):
    return SequenceMatcher(None, a, b).ratio()

def TM_align(loc,pdb_1,pdb_2):
    bashCommand = "/home/tm21372/anaconda3/bin/TMalign "+loc+pdb_1+' '+loc+pdb_2+" -a "

    process = subprocess.Popen(bashCommand.split(), shell=0,  stdout=subprocess.PIPE)
    output, error = process.communicate()
    #print(bashCommand.split())

    i=output.decode("utf-8").split('\n')
    result= {}
    result['protein_1']=i[13].split()[3]
    result['protein_2']=i[14].split()[3]
    result['align_length']=i[16].split()[2][:-1]
    result['RMSD']=i[16].split()[4][:-1]
    result['Seq_ID']=i[16].split()[-1]
    result['TM_score_mean']=i[19].split()[1]
    return result['RMSD']
import operator

def get_pdb_site_type(pdb_ligand_id):
    find_contact=select_record.loc[select_record['ligand_id'] == pdb_ligand_id,'contact_residue_list']
    pdb_site_type=find_contact.iloc[0]
    pdb_site_type=ast.literal_eval(pdb_site_type)
    pdb_site_info=pdb_site_type
    pdb_site_info = ['/' + i[5:] for i in pdb_site_info]
    pdb_site_info = '(' + ' or '.join(pdb_site_info) + ')'
    pdb_site_type=[i.split('/')[4].split('`')[0] for i in pdb_site_type]
    pdb_site_type = dict(Counter(pdb_site_type))
    if 'HOH' in pdb_site_type:
        pdb_site_type.pop('HOH')
    return pdb_site_info,pdb_site_type


parser = ArgumentParser()
parser.add_argument('--file_path', type=str, default=None, help='.pdb file ')
args = parser.parse_args()

try:
    print(loc)
    print(target_sugar_name)
except NameError:
    loc='/home/tm21372/Rosetta/workspace/DL/NAG_all/'
    #D:\Simulation\proj8_sugar_score\piplline_test\result_example
    #D:\Simulation\proj8_sugar_score\piplline_test\clean_redunance
    loc='/home/tm21372/Rosetta/workspace/sugar_protein_pair_dataset/3.5A_cutoff/pair_structure/NAG/'
    print(loc)
    target_sugar_name = 'XYS'


if args.file_path!=None:
    loc=args.file_path



loc_all_pdb_pair=loc
loc_out=loc+'clean_database/'
if os.path.exists(loc+'/clean_database')==False:
    os.mkdir(loc+'/clean_database')
os.chmod(loc_out, 0o777)



target_sugar=target_sugar_name

cluster_record=open(loc_out+'cluster_record.txt','w')
os.chmod(loc_out+'cluster_record.txt', 0o777)

file_list=[]
for f in os.listdir(loc_all_pdb_pair):
    if re.search('(.*)\.pdb', f):
        file_list.append(f)
count_file=len(file_list)
print((count_file),' files in under clearance')
#print(all_file)
clear_list = []
count_d = {}

bind_xml_validation_file='/home/tm21372/Rosetta/workspace/sugar_protein_pair_dataset/3.5A_cutoff/bind_xml_validation_fix_alt_filter.xlsx'
select_record=pd.read_excel(bind_xml_validation_file,sheet_name='link_interface_5_all')


clear_list.append(file_list[0])
count_d[file_list[0]]=1

#print(file_list)

for id___,pdb in enumerate(file_list[:]):
    repeat_count=0


    pdb_ligand_id='/'+pdb.split('_')[0].replace('-','/')
    pdb_site_info,pdb_site_type=get_pdb_site_type(pdb_ligand_id)
    print(id___, pdb_ligand_id)

    cluster_record.write('\n'+str(id___)+'\t'+pdb)

    for clear_pdb in clear_list[0:]:

        ## check not the same .pdb file
        if clear_pdb == pdb:
            continue

        clean_pdb_ligand_id='/'+clear_pdb.split('_')[0].replace('-','/')

        ### check binding residue type
        clean_pdb_site_info,clean_pdb_site_type = get_pdb_site_type(clean_pdb_ligand_id)

        if clean_pdb_site_type!=pdb_site_type:
            #print('\t\tdiffernt residue type composition')
            continue

        print('\t', id___, clear_list.index(clear_pdb), clean_pdb_ligand_id)
        cluster_record.write(str('\t'+str(clear_list.index(clear_pdb)))+'\t'+clear_pdb+'\t'+str(pdb_site_type))
        print('\t\tsame residue type composition')
        ######### load pdb structure
        cmd.reinitialize()
        cmd.load(loc_all_pdb_pair + pdb, 'pdb_')
        cmd.load(loc_all_pdb_pair + clear_pdb, 'clean_pdb')



        ### check overall rmsd

        #overall_rmsd=float(TM_align(loc_all_pdb_pair,clear_pdb,pdb))
        overall_rmsd=cmd.align('pdb_ and backbone','clean_pdb and backbone')[0]
        print('\t\toverall_bb_rmsd : ',overall_rmsd)
        cluster_record.write('\t{:2f}'.format(overall_rmsd))
        if overall_rmsd>=2 or overall_rmsd<0:
            continue


        ### check binding site rmsd (abord)
        #print('pdb_site', 'pdb_ and (' + pdb_site_info +')')
        #print('clean_pdb_site', 'clean_pdb and (' + clean_pdb_site_info + ')')
        cmd.select('pdb_site','pdb_ and ('+pdb_site_info+' or /'+pdb_ligand_id[5:]+')')
        cmd.select('clean_pdb_site', 'clean_pdb and (' + clean_pdb_site_info + ' or /' + clean_pdb_ligand_id[5:] + ')')
        sugar_align=cmd.align('pdb_ and /' + pdb_ligand_id[5:],'clean_pdb_site /' + clean_pdb_ligand_id[5:])
        site_align=cmd.align('pdb_site','clean_pdb_site', cycles=0, transform=0,object='aln')
        near_rmsd=site_align[0]
        print('\t\tnear_rmsd : ', near_rmsd)
        cluster_record.write('\t{:2f}'.format(near_rmsd))
        if near_rmsd >=1 or near_rmsd<0:
            continue





        ### add record
        count_d[clear_pdb]=count_d[clear_pdb]+1
        #if cmd.select(pdb[:-4]+' and /////CA')>cmd.select(clear_pdb[:-4]+' and /////CA'):
        #    clear_list.remove(clear_pdb)
        #    clear_list.append(pdb)
        #    count_d[pdb]=count_d[clear_pdb]
        #    count_d.pop(clear_pdb)
        repeat_count=repeat_count+1
        cmd.reinitialize()



        if repeat_count==1:
            break

    if repeat_count==0:
        print('\tcreate a new cluster')
        clear_list.insert(0,pdb)
        count_d[pdb]=1
    else:
        print('\tadd to exist cluster ', )

cluster_record.close()

print('\n')
with open(loc_out+'clean_redundant_record.txt','w') as record:
    for i in count_d:
        if count_d[i]>1:
            print(i,count_d[i])
        shutil.copy(loc_all_pdb_pair+i, loc_out+i[:-4]+'_'+str(count_d[i])+'.pdb')
        record.write(i+'\t'+str(count_d[i])+'\n')

print('\nIn total',len(count_d),' non-redundant file in ',(count_file))
os.chmod(loc_out+'clean_redundant_record.txt', 0o777)

#cmd.hide('cartoon')
#cmd.show('line','near')
#cmd.zoom('near')
#cmd.save(loc_all_pdb_pair+'test.pse')


#for seq_index in list(match_d):
#    if len(match_d[seq_index])>1:
#        for i in match_d[seq_index][1:]:
#            os.remove(loc+i)


