import os,re,pymol,math
from pymol import cmd,stored
from tqdm import tqdm
from bs4 import BeautifulSoup

loc='/home/tm21372/Rosetta/workspace/sugar_validation/'

sugar_list=[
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
'bdp',
'bgc',
'gal',
'gcu',
'glc',
'nag',
]

sugar_list=[i.upper() for i in sugar_list]

file_list=[]
for f in os.listdir(loc):
    if re.search('(.*)\.xml', f):
        file_list.append(f)
count_file=len(file_list)
print(str(count_file)+' files in under validate')

out_record=open(loc+'xml_ligand_validation.txt','w')
os.chmod(loc+'xml_ligand_validation.txt', 0o777)
out_record.write(('pdb' + '\t' + str('reso') + '\t' + 'resname' + '\t' + 'model' + '\t' +
                  'chain' + '\t' + 'resnum' + '\t' + 'altcode' + '\t' +
                      'owab' + '\t' + 'avgoccu' + '\t' + 'rscc' + '\t' +
                      'rsr' + '\t'))
out_record.write(str(('out_property')) + '\t' + str(('clash')) + '\t' + str(('out_bond')) + '\t' + str(
    ('out_angle')) + '\t' + str(('out_torsion')) + '\t' + ('bond_Z') + '\t' + ('angle_Z'))
out_record.write('\n')

electric_density_unverif_list=[]
unseen_ligand_list=[]
target_sugar_list=[]

all_ligand_list=[]
pass_reso_list=[]
pass_electri_list=[]
pass_bond_angle_Z_list=[]
pass_0_out_list=[]

for xml in tqdm(file_list[0:]): #['6vsz_validation.xml','5kwb_validation.xml']:#
    with open(loc+xml,'r') as f:
        context=f.read()
        bs_data=BeautifulSoup(context,'xml')
        f.close()
        print(xml)

    ############# find ligand in file
    try:
        entry_ligand_list=bs_data.find('Entry')['RestypesNotcheckedForBondAngleGeometry'].split(',')
    except KeyError:
        entry_ligand_list=[]

    ligand_list=[i['resname'] for i in bs_data.find_all('ModelledSubgroup') if 'mogul_bonds_rmsz' in str(i)]
    ion_list=[i['resname'] for i in bs_data.find_all('ModelledSubgroup') if 'mogul-ignore' in str(i)]
    ligand_list=ligand_list+ion_list

    for i in ligand_list:
        if i not in sugar_list:
            unseen_ligand_list.append(i)
        else:
            target_sugar_list.append(i)

    #print('\tdefined and undefined ligand:',len(target_sugar_list),len(unseen_ligand_list))

    to_analysis_ligand_list=list(set(ligand_list+entry_ligand_list))
    print('\tto analysis ligand type  :',len(to_analysis_ligand_list),to_analysis_ligand_list)

    ############# iterate each ligand type that going to analysis
    found_lig_list=bs_data.find_all('ModelledSubgroup',attrs={'resname' : to_analysis_ligand_list})
    print('\tto analysis ligand entity:',len(found_lig_list))

    ############# find file resolution
    reso=bs_data.find('Entry')['PDB-resolution']
    print('\tPDB-resolution: ',reso)
    ############ filter 1: resolution
    try:
        if float(reso) > 3:
            continue
    except ValueError:
        continue
    pass_reso_list.extend([found_lig['resname'] for found_lig in found_lig_list])

    for found_lig in found_lig_list:
        ############ filter 2: electric density
        try:

            if float(found_lig['owab'])>80 or float(found_lig['avgoccu'])<0.9 or float(found_lig['rscc'])<0.8 or float(found_lig['rsr'])>0.3:
                #print('\tbad ligand found')
                continue
        except KeyError:
            electric_density_unverif_list.append(xml)
            print('\telectric density unverified')
            break
        pass_electri_list.append(found_lig['resname'])
        print(xml[:4],found_lig['resname'],found_lig['model'],found_lig['chain'],found_lig['resnum'],found_lig['altcode'],found_lig['owab'],found_lig['avgoccu'],found_lig['rscc'],found_lig['rsr'])
        #print(found_lig)

        clash=(found_lig.find_all('clash'))
        out_torsion=(found_lig.find_all('mog-torsion-outlier'))
        out_angle=(found_lig.find_all('mog-angle-outlier'))
        out_bond=(found_lig.find_all('mog-bond-outlier'))
        out_property=(found_lig.find_all())
        try:
            angle_Z=found_lig['mogul_angles_rmsz']
            bond_Z=found_lig['mogul_bonds_rmsz']
        except KeyError:
            angle_Z,bond_Z=-1,-1
        ############ filter 3: bond/angle Zscore
        if abs(float(angle_Z))>2 or abs(float(bond_Z))>2:
            continue
        pass_bond_angle_Z_list.append(found_lig['resname'])
        print('\t',len(out_property),len(clash),len(out_bond),len(out_angle),len(out_torsion),bond_Z,angle_Z)

        out_record.write((xml[:4]+'\t'+str(reso)+'\t'+found_lig['resname']+'\t'+found_lig['model']+'\t'+found_lig['chain']+'\t'+found_lig['resnum']+'\t'+found_lig['altcode']+'\t'+found_lig['owab']+'\t'+found_lig['avgoccu']+'\t'+found_lig['rscc']+'\t'+found_lig['rsr']+'\t'))
        out_record.write(str(len(out_property))+'\t'+str(len(clash))+'\t'+str(len(out_bond))+'\t'+str(len(out_angle))+'\t'+str(len(out_torsion))+'\t'+str(bond_Z)+'\t'+str(angle_Z))
        out_record.write('\n')

        ############ filter 4 (too restrict): outlier property
        if len(out_property)==0:
            print('\texecellent ligand')
            pass_0_out_list.append(found_lig['resname'])

out_record.close()

########## output ligand frequency record
print(' output ligand frequency record...')
all_ligand_list=target_sugar_list+unseen_ligand_list

print(len(all_ligand_list),len(pass_reso_list),len(pass_electri_list),len(pass_bond_angle_Z_list),len(pass_0_out_list))

abs_all_ligand_list=list(set(all_ligand_list))
abs_all_ligand_list.append('test')
ligand_freq_dict={}
for i in abs_all_ligand_list:
    count_list=[1 for ii in all_ligand_list if ii==i]
    count=sum(count_list)
    ligand_freq_dict[i]=count
print(ligand_freq_dict)

abs_pass_reso_list=list(set(pass_reso_list))
pass_reso_list_freq_dict={}
for i in abs_all_ligand_list:
    count_list=[1 for ii in pass_reso_list if ii==i]
    count=sum(count_list)
    pass_reso_list_freq_dict[i]=count
print(pass_reso_list_freq_dict)

abs_pass_electri_list=list(set(pass_electri_list))
pass_electri_list_freq_dict={}
for i in abs_all_ligand_list:
    count_list=[1 for ii in pass_electri_list if ii==i]
    count=sum(count_list)
    pass_electri_list_freq_dict[i]=count
print(pass_electri_list_freq_dict)

abs_pass_bond_angle_Z_list=list(set(pass_bond_angle_Z_list))
pass_bond_angle_Z_list_freq_dict={}
for i in abs_all_ligand_list:
    count_list=[1 for ii in pass_bond_angle_Z_list if ii==i]
    count=sum(count_list)
    pass_bond_angle_Z_list_freq_dict[i]=count
print(pass_bond_angle_Z_list_freq_dict)

abs_pass_0_out_list=list(set(pass_0_out_list))
pass_0_out_list_freq_dict={}
for i in abs_all_ligand_list:
    count_list=[1 for ii in pass_0_out_list if ii==i]
    count=sum(count_list)
    pass_0_out_list_freq_dict[i]=count
print(pass_0_out_list_freq_dict)




with open(loc + 'ligand_freq_dict_filter.txt', 'w') as out_file:
    for i in ligand_freq_dict:
        if i in sugar_list:
            seen=1
        else:
            seen=0
        out_file.write(i+'\t'+str(seen)+'\t'+str(ligand_freq_dict[i])+'\t'+str(pass_reso_list_freq_dict[i])+'\t'+str(pass_electri_list_freq_dict[i])+'\t'+str(pass_bond_angle_Z_list_freq_dict[i])+'\t'+str(pass_0_out_list_freq_dict[i])+'\n')
    out_file.close()
os.chmod(loc + 'ligand_freq_dict_filter.txt', 0o777)

########## output electric density unverified xml record
print(' output electric density unverified xml record...')
with open(loc + 'electric_density_unverif_list.txt', 'w') as out_file:
    for i in electric_density_unverif_list:
        out_file.write(i+'\n')
    out_file.close()
os.chmod(loc + 'electric_density_unverif_list.txt', 0o777)