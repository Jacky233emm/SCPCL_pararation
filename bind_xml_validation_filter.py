#import seaborn as sns
import pandas as pd
import os, re ,sys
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




#pd.set_option('display.max_columns', 1000)

loc='/home/tm21372/Rosetta/workspace/sugar_validation/sugar_protein_validation/'
#file='to_keep_validation_sugar_pdb.csv'
file='to_keep_validation.txt'
data = pd.read_table(loc+file,sep='\t'
                     )

data['resnum_str']= data['resnum'].astype("string")
data['altcode_str']=data['altcode'].str.strip()

data['pdb']=data['pdb'].str.upper()

data['ligand_id']=None
data["linkage_count"]=None
data['link_to_protein']=None
data['link_to_ligand']=None
data["contact_all_count"]=None
data["contact_too_close"]=None
data["bad_contact_aa"]=None
data["bad_contact_other"]=None
data["contact_aa_count"]=None
data["contact_solv_count"]=None
data["contact_sugar_count"]=None
data["contact_ion_count"]=None
data["contact_undefined_count"]=None




data["link_residue_list"]=None
data["contact_residue_list"]=None
data["too_close_residue_list"]=None
data["bad_contact_aa_list"]=None
data["bad_contact_other_list"]=None

ligand_id = '/' + data['pdb'] + '//' + data['chain'] + '/' + data['resname'] + '`' + data['resnum_str']+'/`'+data['altcode_str']
data['ligand_id']=ligand_id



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


keep_sugar_selection=' or '.join([ '////'+i for i in keep_ligand_list if keep_ligand_dict[i]!=2 ])
keep_ion_selection=' or '.join([ '////'+i for i in keep_ligand_list if keep_ligand_dict[i]==2 ])
#print(keep_sugar_selection)
#print(keep_ion_selection)



#print(data)

to_keep_pdb_list=list(set(data['pdb'].to_list()))
print(len(to_keep_pdb_list),'.pdb files to be processed')


###### remove .pdb file that with only ion, no sugar
if 0==1:
    no_sugar_pdb_list=[]
    for pdb in to_keep_pdb_list[0:]:
        #print(pdb)
        ligand_in_pdb = data[data['pdb'] == pdb]
        #print(ligand_in_pdb)
        ligand_list=ligand_in_pdb['resname'].tolist()

        ligand_keep_type_list=[keep_ligand_dict[i] for i in ligand_list]
        if 1 not in ligand_keep_type_list and 3 not in ligand_keep_type_list:
            print('no sugar molecule',ligand_list,ligand_keep_type_list)
            no_sugar_pdb_list.append(pdb)
            data=data[data['pdb']!=pdb]
    print(len(no_sugar_pdb_list),'files doesn\'t include a sugar ')
    #print(data)
    data.to_csv(r'D:\Simulation\proj21 predictor_rosetta_refilter\ligand_validation_xml\to_keep_validation_sugar_pdb.csv', index=None, sep=' ', mode='w')

error_pdb_record=open(loc+'error_pdb_record.txt','a')
os.chmod(loc + 'error_pdb_record.txt', 0o777)

error_pdb=open(loc+'error_pdb_record.txt','r')
error_pdb_list=list(set([i.split('\t')[0] for i in error_pdb.readlines()]))
error_pdb.close()
print('error_pdb_list:',len(error_pdb_list),error_pdb_list)


for pdb in tqdm(error_pdb_list):#tqdm(to_keep_pdb_list[:]):#['4zzu','2nr6']:#['8AGK','8AGB','7UNF','7R55','7PRS','6ZJH','6ZJ1','7NYL'][0:1]:#['1V6K']:#  #['2WHL']:#['5LCE']:#
    try:
        print(pdb)
        pdb_file_path = list(filter(re.compile('.+/'+pdb.upper() + '.pdb').match, file_list))#loc + pdb + '.pdb'
        no_pdb_file = 0
        if pdb_file_path!=[]:
            pdb_file_path=pdb_file_path[0]
        else:
            no_pdb_file=1

        print('/'+pdb.upper() + '.pdb',pdb_file_path)
        #blockPrint()

        pdb=pdb.upper()

        print('\n'+pdb)
        ligand_in_pdb = data[(data['pdb'] == pdb)]
        #print(ligand_in_pdb)
        ligand_list = ligand_in_pdb['resname'].tolist()
        ligand_keep_type_list = [keep_ligand_dict[i] for i in ligand_list]
        print(ligand_list,ligand_keep_type_list)


        if no_pdb_file==0:
            cmd.load(pdb_file_path)
            with open(pdb_file_path,'r') as read_pdb:
                context=read_pdb.read()
                read_pdb.close()
        else:
            cmd.fetch(pdb)
            context=''
        ####### get ligand linkage info
        link_context=re.findall(r'LINK         [A-Z].+',context)
        linked_ligand_list=[]
        for i in link_context:

            res1_atom, res1_alt,res1_name,res1_chain,res1_num=i[13:16].strip(),i[16:17].strip(),i[17:20].strip(),i[21:22].strip(),i[22:26].strip()
            i=i[30:]
            res2_atom, res2_alt, res2_name, res2_chain, res2_num = i[13:16].strip(), i[16:17].strip(), i[17:20].strip(), i[21:22].strip(), i[22:26].strip()

            #print(res1_atom,res1_alt,res1_name,res1_chain,res1_num,res2_atom, res2_alt, res2_name, res2_chain, res2_num)
            linked_ligand_record = ['/' + pdb + '//' + res1_chain + '/' + res1_name + '`' + res1_num + '/`' + \
                        res1_alt ,'/' + pdb + '//' + res2_chain + '/' + res2_name + '`' + res2_num + '/`' + \
                               res2_alt]
            linked_ligand_list.append(linked_ligand_record)
        print('LINK record: ',len(linked_ligand_list))
        linked_ligand_id_list=[]
        for i in linked_ligand_list:
            linked_ligand_id_list.extend(i)
        print('residue that have LINK :',len(linked_ligand_id_list))


        linking_chain_list=[[i] for i in list(set(linked_ligand_id_list))]
        linking_ligand_list=[[i] for i in list(set(linked_ligand_id_list))]

        print('begin: ',len(linking_chain_list),linking_chain_list)
        for chain in set(tuple(i) for i in linked_ligand_list):
            #print(chain)
            lig0_chain=[i for i in linking_chain_list if chain[0] in i ][0]
            lig1_chain = [i for i in linking_chain_list if chain[1] in i][0]
            #print(lig0_chain,lig1_chain)
            linking_chain_list.remove(lig0_chain)
            if lig0_chain!=lig1_chain:
                linking_chain_list.remove(lig1_chain)
                linking_chain_list.append(lig0_chain+lig1_chain)
            else:
                linking_chain_list.append(lig0_chain )
            #print(len(linking_chain_list),linking_chain_list)

        for chain in linking_chain_list:
            print(chain)


        print('\n')
        for index, row in ligand_in_pdb.iterrows():
            #print(row.to_string())
            #if row['to_keeP_type']==2:
            #   continue

            linkage_count=len([i for i in linked_ligand_id_list if i==row['ligand_id']])
            linking_residue_list = [list(set(i) - set([row['ligand_id']]))[0] for i in linked_ligand_list if
                                    row['ligand_id'] in i]
            if linkage_count>0:
                link_to_protein= 0 if cmd.select('link_polymer','('+' or '.join(linking_residue_list)+') and polymer')==0 else 1
                link_to_ligand=  0 if  cmd.select('link_polymer', '(' + ' or '.join(linking_residue_list) + ') and not polymer') ==0 else 1
            else:
                link_to_protein=0
                link_to_ligand=0
            select_tar=cmd.select('tar',row['ligand_id'])
            print(row['ligand_id'],select_tar,linkage_count,linking_residue_list,link_to_protein,link_to_ligand)

            ############## select alter residue
            tar_all_alt='/'.join(row['ligand_id'].split('/')[:-1])
            cmd.select('tar_all_alt', tar_all_alt)

            blockPrint()
            tar_all_alt_atom={'atom_list':[]}
            cmd.iterate('tar_all_alt','atom_list.append([chain,resn, resi, alt])',space=tar_all_alt_atom)
            enablePrint()
            tar_other_alt_resi = list(
                set(['/' + pdb + '//' + i[0] + '/' + i[1] + '`' + i[2] + '/`' + i[3] for i in tar_all_alt_atom['atom_list']])-set([row['ligand_id']]))

            other_alt_resi_chain_all=[]
            print('\tother alt:', tar_other_alt_resi)

            for alt_resi in tar_other_alt_resi:

                other_alt_resi_chain=[i for i in linking_chain_list if alt_resi in i]

                if other_alt_resi_chain !=[]:
                    other_alt_resi_chain=other_alt_resi_chain[0]
                    ### if other alt is in the same linking chain of targeted alt, add other alt only
                    if row['ligand_id'] in other_alt_resi_chain:
                        other_alt_resi_chain_all.append(alt_resi)
                    ### if other alt is  in LINK, add the whole linking chain
                    else:
                        other_alt_resi_chain_all.extend(other_alt_resi_chain)
                ### if other alt is not in LINK, add other alt only
                else:
                    other_alt_resi_chain_all.append(alt_resi)

                if len(alt_resi)>0:
                    alt_stat=alt_resi[-1]
                    cmd.remove('alt '+alt_stat)
            print(other_alt_resi_chain_all)




            ##### select all residue on interface not link
            cmd.select('interface_atom','(tar and not hydrogen) around 3.5 and not hydrogen')
            cmd.select('interface_atom_extra','(tar and not hydrogen) around 4.5 and not hydrogen and (////HIS or ////TRP or ////TYR or ////PHE)')
            cmd.select('interface','interface_atom or interface_atom_extra')

            blockPrint()
            interface_atom={'atom_list':[]}
            cmd.iterate('interface','atom_list.append([chain,resn, resi, alt])',space=interface_atom)
            enablePrint()

            with open(val_file_loc+pdb.lower()+'_validation.xml','r') as f:
                context = f.read()
                bs_data = BeautifulSoup(context, 'xml')
                f.close()
            neighbor_resi_list = list(set(['/' + pdb + '//' + i[0] + '/' + i[1] + '`' + i[2] + '/`' + i[3] for i in interface_atom['atom_list']]))


            ########## find bad contact residue
            bad_neighbor_residue_list=[]
            for neighbor_resi in neighbor_resi_list:
                print(neighbor_resi)
                i=neighbor_resi.split('/')


                to_find_altcode=i[-1].split('`')[1]
                if to_find_altcode=='':
                    to_find_altcode=' '
                to_find_chain=i[3]
                to_find_resnum=(i[4].split('`')[1])
                to_find_resname=i[4].split('`')[0]
                print(i,to_find_altcode,to_find_chain,to_find_resnum,to_find_resname)

                found_lig=bs_data.find('ModelledSubgroup',attrs={'resname' : to_find_resname,'resnum':to_find_resnum,'altcode':to_find_altcode,'chain':re.compile(to_find_chain+'.*')})
                #print(found_lig)
                try:
                    angle_Z = found_lig['mogul_angles_rmsz']
                    bond_Z = found_lig['mogul_bonds_rmsz']
                except KeyError:
                    angle_Z, bond_Z = -1, -1
                except TypeError:
                    bad_neighbor_residue_list.append(neighbor_resi)
                    continue
                out_property = found_lig.find_all()
                if float(found_lig['owab']) > 80 or float(found_lig['avgoccu']) < 0.9 or float(
                        found_lig['rscc']) < 0.8 or float(found_lig['rsr']) > 0.3 or abs(float(angle_Z))>2 or abs(float(bond_Z))>2 or len(out_property)>2:
                    #print('contact residue bad',neighbor_resi,found_lig['owab'],found_lig['avgoccu'],found_lig['rscc'],found_lig['rsr'],abs(float(angle_Z)),abs(float(bond_Z)),len(out_property))
                    bad_neighbor_residue_list.append(neighbor_resi)


            interface_resi_list_all=list(set(neighbor_resi_list)-set(linking_residue_list)-set(other_alt_resi_chain_all))
            interface_resi_list_no_alt_label=list(set(['/'.join(i.split('/')[:-1]) for i in interface_resi_list_all]))
            print('\t',len(interface_resi_list_no_alt_label),interface_resi_list_all)
            all_resi_count=len(interface_resi_list_no_alt_label)

            ##### select all residue with too close distance and not LINK record
            cmd.select('interface_atom', '(tar and not hydrogen) around 2 and not hydrogen ')
            # cmd.select('interface_atom_extra','(tar and not hydrogen) around 4.5 and not hydrogen and (////HIS or ////TRP or ////TYR or ////PHE)')
            cmd.select('interface', 'interface_atom ')

            blockPrint()
            interface_atom = {'atom_list': []}
            cmd.iterate('interface', 'atom_list.append([chain,resn, resi, alt])', space=interface_atom)
            enablePrint()

            neighbor_resi_list = list(
                set(['/' + pdb + '//' + i[0] + '/' + i[1] + '`' + i[2] + '/`' + i[3] for i in interface_atom['atom_list']]))
            interface_resi_list = list(set(neighbor_resi_list) - set(linking_residue_list) - set(other_alt_resi_chain_all))
            too_close_no_record = list(set(['/'.join(i.split('/')[:-1]) for i in interface_resi_list]))
            print('\t', len(too_close_no_record),'too close', interface_resi_list)
            too_close_count = len(too_close_no_record)
            too_close_resi_list=interface_resi_list


            ##### select solvent residue on interface not link
            cmd.select('interface_atom','(tar and not hydrogen) around 3.5 and not hydrogen and solvent')
            #cmd.select('interface_atom_extra','(tar and not hydrogen) around 4.5 and not hydrogen and (////HIS or ////TRP or ////TYR or ////PHE)')
            cmd.select('interface','interface_atom ')

            blockPrint()
            interface_atom={'atom_list':[]}
            cmd.iterate('interface','atom_list.append([chain,resn, resi, alt])',space=interface_atom)
            enablePrint()

            neighbor_resi_list=list(set([ '/' + pdb + '//' + i[0] + '/' + i[1]  + '`' + i[2]  + '/`' + i[3]  for i in interface_atom['atom_list']]))
            interface_resi_list=list(set(neighbor_resi_list)-set(linking_residue_list)-set(other_alt_resi_chain_all))
            interface_resi_list_no_alt_label = list(set(['/'.join(i.split('/')[:-1]) for i in interface_resi_list]))
            print('\t',len(interface_resi_list_no_alt_label),interface_resi_list)
            solv_count=len(interface_resi_list_no_alt_label)

            ##### select sugar residue on interface not link
            cmd.select('interface_atom', '(tar and not hydrogen) around 3.5 and not hydrogen and ('+keep_sugar_selection+')')
            # cmd.select('interface_atom_extra','(tar and not hydrogen) around 4.5 and not hydrogen and (////HIS or ////TRP or ////TYR or ////PHE)')
            cmd.select('interface', 'interface_atom ')

            blockPrint()
            interface_atom = {'atom_list': []}
            cmd.iterate('interface', 'atom_list.append([chain,resn, resi, alt])', space=interface_atom)
            enablePrint()

            neighbor_resi_list = list(
                set(['/' + pdb + '//' + i[0] + '/' + i[1] + '`' + i[2] + '/`' + i[3] for i in interface_atom['atom_list']]))
            interface_resi_list = list(set(neighbor_resi_list) - set(linking_residue_list) - set(other_alt_resi_chain_all))
            interface_resi_list_no_alt_label = list(set(['/'.join(i.split('/')[:-1]) for i in interface_resi_list]))
            print('\t', len(interface_resi_list_no_alt_label), interface_resi_list)
            sugar_count = len(interface_resi_list_no_alt_label)

            ##### select ion residue on interface not link
            cmd.select('interface_atom', '(tar and not hydrogen) around 3.5 and not hydrogen and ('+keep_ion_selection+')')
            # cmd.select('interface_atom_extra','(tar and not hydrogen) around 4.5 and not hydrogen and (////HIS or ////TRP or ////TYR or ////PHE)')
            cmd.select('interface', 'interface_atom ')

            blockPrint()
            interface_atom = {'atom_list': []}
            cmd.iterate('interface', 'atom_list.append([chain,resn, resi, alt])', space=interface_atom)
            enablePrint()

            neighbor_resi_list = list(
                set(['/' + pdb + '//' + i[0] + '/' + i[1] + '`' + i[2] + '/`' + i[3] for i in interface_atom['atom_list']]))
            interface_resi_list = list(set(neighbor_resi_list) - set(linking_residue_list) - set(other_alt_resi_chain_all))
            interface_resi_list_no_alt_label = list(set(['/'.join(i.split('/')[:-1]) for i in interface_resi_list]))
            print('\t', len(interface_resi_list_no_alt_label), interface_resi_list)
            ion_count = len(interface_resi_list_no_alt_label)

            ##### select polymer residue on interface not link
            cmd.select('interface_atom','(tar and not hydrogen) around 3.5 and not hydrogen and polymer')
            cmd.select('interface_atom_extra','(tar and not hydrogen) around 4.5 and not hydrogen and (////HIS or ////TRP or ////TYR or ////PHE)')
            cmd.select('interface','interface_atom or interface_atom_extra')

            blockPrint()
            interface_atom={'atom_list':[]}
            cmd.iterate('interface','atom_list.append([chain,resn, resi, alt])',space=interface_atom)
            #enablePrint()



            neighbor_resi_list=list(set([ '/' + pdb + '//' + i[0] + '/' + i[1]  + '`' + i[2]  + '/`' + i[3]  for i in interface_atom['atom_list']]))
            interface_resi_list=list(set(neighbor_resi_list)-set(linking_residue_list)-set(other_alt_resi_chain_all))
            interface_resi_list_no_alt_label = list(set(['/'.join(i.split('/')[:-1]) for i in interface_resi_list]))
            print('\t',len(interface_resi_list_no_alt_label),interface_resi_list)
            aa_resi_count=len(interface_resi_list_no_alt_label)



            bad_neighbor_aa_list=[i for i in interface_resi_list if i in bad_neighbor_residue_list]
            bad_neighbor_not_aa_list=list(set(bad_neighbor_residue_list)-set(bad_neighbor_aa_list))

            bad_neighbor_aa_list_no_alt_label = list(set(['/'.join(i.split('/')[:-1]) for i in bad_neighbor_aa_list]))
            bad_neighbor_not_aa_list_no_alt_label = list(set(['/'.join(i.split('/')[:-1]) for i in  bad_neighbor_not_aa_list]))

            print('\tbad neighbor aa',bad_neighbor_aa_list,bad_neighbor_not_aa_list)

            data.loc[data['ligand_id'] == row['ligand_id'], 'contact_all_count'] = all_resi_count
            data.loc[data['ligand_id'] == row['ligand_id'], 'contact_too_close'] = too_close_count
            data.loc[data['ligand_id'] == row['ligand_id'], 'contact_aa_count'] = aa_resi_count
            data.loc[data['ligand_id'] == row['ligand_id'], 'contact_solv_count'] = solv_count
            data.loc[data['ligand_id'] == row['ligand_id'], 'contact_sugar_count'] = sugar_count
            data.loc[data['ligand_id'] == row['ligand_id'], 'contact_ion_count'] = ion_count
            data.loc[data['ligand_id'] == row['ligand_id'], 'contact_undefined_count'] = all_resi_count - aa_resi_count-solv_count-sugar_count-ion_count


            data.loc[data['ligand_id'] == row['ligand_id'], 'contact_residue_list'] = str(interface_resi_list_all)
            data.loc[data['ligand_id'] == row['ligand_id'], 'too_close_residue_list'] = str(too_close_resi_list)

            data.loc[data['ligand_id']==row['ligand_id'],'linkage_count']=linkage_count
            data.loc[data['ligand_id'] == row['ligand_id'], 'linking_residue_list'] = str(linking_residue_list)
            data.loc[data['ligand_id'] == row['ligand_id'], 'link_to_protein'] = link_to_protein
            data.loc[data['ligand_id'] == row['ligand_id'], 'link_to_ligand'] = link_to_ligand

            data.loc[data['ligand_id'] == row['ligand_id'], 'bad_contact_aa'] = len(bad_neighbor_aa_list_no_alt_label)
            data.loc[data['ligand_id'] == row['ligand_id'], 'bad_contact_other'] = len(bad_neighbor_not_aa_list_no_alt_label)

            data.loc[data['ligand_id'] == row['ligand_id'], 'bad_contact_aa_list'] = str(bad_neighbor_aa_list)
            data.loc[data['ligand_id'] == row['ligand_id'], 'bad_contact_other_list'] = str((bad_neighbor_not_aa_list))

        ligand_in_pdb = data[(data['pdb'] == pdb) ]
        print(ligand_in_pdb.to_string())
        enablePrint()
    except Exception as e:
        print(e)
        error_pdb_record.write(pdb+'\t'+str(e)+'\n')
        #raise RuntimeError
    cmd.reinitialize()




data.to_csv(loc+'bind_xml_validation_471.txt', sep='\t', index=False)
os.chmod(loc + 'bind_xml_validation_471.txt', 0o777)