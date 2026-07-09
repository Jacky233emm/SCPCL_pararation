#import seaborn as sns
import pandas as pd
import os, re ,sys
import ast
from pymol import cmd,stored
from tqdm import tqdm
import json
import statistics
from bs4 import BeautifulSoup


# Disable
def blockPrint():
    sys.stdout = open(os.devnull, 'w')

# Restore
def enablePrint():
    sys.stdout = sys.__stdout__

pdb_dir_2='/home/tm21372/Rosetta/workspace/extend_sugar_database/'
pdb_dir_1='/home/tm21372/Rosetta/workspace/DL/'
pdb_dir_3='/home/tm21372/Rosetta/workspace/extend_sugar_database/additional/'
val_file_loc='/home/tm21372/Rosetta/workspace/sugar_validation/'

sub_folder_list_1=[
    'GLC_more/',
'BDP_all/',
'GCU_all/',
'NAG_all/',
'BGC_all/',
'GAL_all/',
]
sub_folder_list_2=[
'sucrose',
'xys',
'sia',
'SGN',
'man',
'RP5',
'NGA',
'BG6',
'fru',
'fuc',
'G6P',
'maltose',
'rib',
'A2G',
'ara',
'ASG',
]

file_list=[]
for folder in sub_folder_list_1:
    for f in os.listdir(pdb_dir_1+'/'+folder+'/'):
        if re.search('.*\.pdb',f):
            file_list.append(pdb_dir_1+'/'+folder+'/'+f)

for folder in sub_folder_list_2:
    for f in os.listdir(pdb_dir_2+'/'+folder+'/'):
        if re.search('.*\.pdb',f):
            file_list.append(pdb_dir_2+'/'+folder+'/'+f)

for f in os.listdir(pdb_dir_3):
    if re.search('.*\.pdb',f):
        file_list.append(pdb_dir_3+f)
print(len(file_list),' files found')

keep_ligand_list=[
'NAG',
'MAN',
'GLC',
'BGC',
'GAL',
'FUC',
'SIA',
'FRU',
'A2G',
'NGA',
'XYS',
'G6P',
'BDP',
'BG6',
'GCU',
'SGN',
'RIB',
'ARA',
'ASG',
'RP5',
'CA',
'ZN',
'MG',
'MN',
'CU',
'CD',
'FE',
'BMA',
'GLA',
'XYP',
'NDG',
'RAM',
'BOG',
'AC1',
'FUL',
'MMA',
'AAL',
'SGC',
'XXR',

]
keep_ligand_dict={
'NAG':1,
'MAN':1,
'GLC':1,
'BGC':1,
'GAL':1,
'FUC':1,
'SIA':1,
'FRU':1,
'A2G':1,
'NGA':1,
'XYS':1,
'G6P':1,
'BDP':1,
'BG6':1,
'GCU':1,
'SGN':1,
'RIB':1,
'ARA':1,
'ASG':1,
'RP5':1,
'CA':2,
'ZN':2,
'MG':2,
'MN':2,
'CU':2,
'CD':2,
'FE':2,
'BMA':3,
'GLA':3,
'XYP':3,
'NDG':3,
'RAM':3,
'BOG':3,
'AC1':3,
'FUL':3,
'MMA':3,
'AAL':3,
'SGC':3,
'XXR':3,

}



loc='/home/tm21372/Rosetta/workspace/sugar_protein_pair_dataset/3.5A_cutoff/'
out_site=loc+'site_structure/'
out_pair=loc+'pair_structure/'
if os.path.exists(out_site) == False:
    os.mkdir(out_site)
if os.path.exists(out_pair) == False:
    os.mkdir(out_pair)
os.chmod(out_site, 0o777)
os.chmod(out_pair, 0o777)

selected_record_file='bind_xml_validation_fix_alt_filter.xlsx'


select_record=pd.read_excel(loc+selected_record_file,sheet_name='link_interface_5_supp')

#select_record=select_record[select_record['contact_residue_list'].str.contains(r'`[A-Za-z]')]
#print(select_record.to_string())


#select_record=select_record[select_record['ligand_id']=='/3ALU//E/GLA`3/`']
### /3ALU//E/GLA`3/` with sugar+ion+water+other in binding
### /4YEF//N/GLC`1/`A with alter state target sugar and protein
###  /4ZZU//D/SGC`1/`B with alter state target sugar only
### /4ASL//B/NGA`1/` /2YFT//B/FRU`3/` with alter state protein only
for index, row in tqdm(select_record.iterrows()):
    cmd.reinitialize()
    pdb=(row['pdb'])
    print(row['ligand_id'])

    ### load structure file
    pdb_file_path = list(filter(re.compile('.+/' + pdb.upper() + '.pdb').match, file_list))  # loc + pdb + '.pdb'
    no_pdb_file = 0
    if pdb_file_path != []:
        pdb_file_path = pdb_file_path[0]
        print('\t',pdb, pdb_file_path)
        cmd.load(pdb_file_path)
    else:
        no_pdb_file = 1
        print('\tcannot find file '+pdb+', load from fetch')
        cmd.fetch(pdb)

    ### select target

    contact_select_list = ast.literal_eval(row['contact_residue_list'])
    if contact_select_list == []:
        continue

    ###### if sugar have alt state, remove other alter state
    if row['ligand_id'].split('/`')[-1]!='':
        alter_state_list=[row['ligand_id'].split('/`')[-1]]
    ###### if sugar no alt state, but protein has alt state, keep each alter state with contact
    else:
        include_alt_contact_select_list=[i for i in contact_select_list if i[-1:]!="`"]
        if include_alt_contact_select_list!=[]:
            ##### remove alt contact resi that is bad
            bad_contact_select_list = ast.literal_eval(row['bad_contact_aa_list'])
            include_alt_contact_select_list = [i for i in include_alt_contact_select_list if i not in bad_contact_select_list]
            pure_include_alt_contact_select_list=list(set([i.split('/`')[0] for i in include_alt_contact_select_list]))
            alt_contact_dict={}
            for i in pure_include_alt_contact_select_list:
                alt_contact_dict[i]=[]
            for i in include_alt_contact_select_list:
                alt_contact_dict[i.split('/`')[0]].append(i.split('/`')[1])
            ##### remove alt contact resi that is not amino acid
            not_aa_alt_contact_list=[]
            alter_state_list = []
            for i in pure_include_alt_contact_select_list:
                if cmd.select(i+' and polymer')==0:
                    del alt_contact_dict[i]
                else:
                    alter_state_list.extend(alt_contact_dict[i])
            alter_state_list=list(set(alter_state_list))
            print(alt_contact_dict,alter_state_list)
        else:
            alter_state_list=['\'\'']

    for alter_state in alter_state_list:

        cmd.reinitialize()
        print('\t save alter_state',alter_state)

        ##### reload rcsb raw structure file
        no_pdb_file = 0
        if pdb_file_path != []:
            cmd.load(pdb_file_path)
        else:
            no_pdb_file = 1
            cmd.fetch(pdb)

        #### remove other alt state
        if alter_state=='\'\'':
            cmd.remove("not ( alt '' or alt A)")
        else:
            cmd.remove("not ( alt '' or alt "+alter_state+")")

        #### output ligand-site/pair structure
        cmd.select('tar', row['ligand_id'])
        contact_select = ' or '.join(contact_select_list)
        cmd.select('contact',contact_select)
        contact_aa_ca_count=cmd.select('contact and /////CA and polymer')


        linking_select_list = ast.literal_eval(row['linking_residue_list'])
        linking_select = ' or '.join(linking_select_list)
        if linking_select_list==[]:
            cmd.select('linking', None)
        else:
            cmd.select('linking', linking_select)

        cmd.select('bind_protein','(bychain(contact and polymer)) and polymer')
        cmd.remove(' not (tar or contact or linking or bind_protein)')

        '''  5E97--C-BDP`1-`_-2g0p10a0i0s3o_pair.pdb
        file naming :
            1st letter: alt state
            *g : linked-glycosidic bond
            *p : linked-glycosylated bond 
            *a : contact aa count (not link)
            *i : contact ion count
            *s : contact sugar count (not link)
            *o : contact water and other undefined molecule count
        '''

        if alter_state=='\'\'':
            alter_state='-'

        ligand_name=(row['ligand_id'].replace('/','-')[1:]+'_'+alter_state+str(len(linking_select_list))+'g'+str(row['link_to_protein'])+'p'+str(contact_aa_ca_count)+'a'+str(row['contact_ion_count'])+'i'+str(row['contact_sugar_count'])+'s'+str(row['contact_solv_count']+row['contact_undefined_count'])+'o')
        cmd.save(out_site+ligand_name+'_site.pdb')
        os.chmod(out_site+ligand_name+'_site.pdb', 0o777)

        cmd.remove('(not polymer ) and (not tar)')
        cmd.save(out_pair + ligand_name + '_pair.pdb')
        os.chmod(out_pair + ligand_name + '_pair.pdb', 0o777)



