#!/bin/bash


### Here need to set: 
### #1 path of scaffold
### #2 number of ternimal to run




### Find all scaffolds
1>origin_list


input="unrelax.list"
while IFS= read -r line

do
#if [[ $line == *"-FRU\`"* ]];then
  echo "$line">>origin_list
#fi
done < "$input"


### Setting number of cores
core_num=15 #2
echo $core_num ternimal running grafting.


### Distribute task in to cores
count=$(grep -c 'pdb' origin_list)
echo $count scaffold are waiting for grafting.
count_dv=$(($count/$core_num))
#echo $count_dv
count_re=$(($count-$core_num*$count_dv))
#echo $count_re

declare -a dv_list=()
for i in $(seq 1 $core_num)
do
    #echo remain $count_re
    a=$count_dv
    if  [ $count_re -gt 0 ]
        then
            a=$(($a+1)) 
            count_re=$(($count_re-1))    
    fi
    dv_list+=("${a}")
done

echo "${dv_list[@]}"
line=0
ter_id=0
for sub in ${dv_list[@]}
do
    ter_id=$(($ter_id+1))
    line=$(($line+$sub))
    echo ternimal $ter_id will run $sub scaffolds
    sub_list=$(grep --perl-regex 'pdb--' origin_list|head -n $line|tail -n $sub)

    
    for i in $sub_list
    do
        echo $i>>sub_l_$ter_id
        #echo $i
    done

    sed -i -e 's/pdb--/pdb /g' sub_l_$ter_id  ##replace -- into space
    sort -nk2 sub_l_$ter_id>process_$ter_id ### sort line by file site (2) and numeric (n)
    awk '{print $1}' process_$ter_id>sub_list_$ter_id

    export list=sub_list_${ter_id}
    #gnome-terminal -- bash -c 'rosetta_scripts.linuxgccrelease -nstruct 1 -parser:protocol no_sugar_relax.xml -out:path:all ./no_sugar_relax -include_sugars -l ${list} -out:prefix nosugar_ @sugar.opt -holes:dalphaball /home/tm21372/Rosetta/main/source/external/DAlpahBall/DAlphaBall.gcc'
    #gnome-terminal -- bash -c 'rosetta_scripts.linuxgccrelease -nstruct 1 -parser:protocol single_sugar_relax.xml -ignore_unrecognized_res -include_sugars -out:path:all ./cst_relax @sugar.opt -out:prefix cre_ -holes:dalphaball /home/tm21372/Rosetta/main/source/external/DAlpahBall/DAlphaBall.gcc -l ${list}'
    #gnome-terminal -- bash -c 'rosetta_scripts.linuxgccrelease -parser:protocol relax.xml -out:path:all ./ -include_sugars -l ${list} -out:prefix relax_-relax:constrain_relax_to_start_coords -out:file:scorefile relax_score.sc'

### running
    gnome-terminal -- bash -c 'rosetta_scripts.linuxgccrelease -nstruct 1 -parser:protocol single_sugar_relax_fast.xml -include_current -ignore_unrecognized_res -include_sugars -out:path:all ./cst_fast -out:prefix cfr_ -holes:dalphaball ./DAlphaBall.gcc -l ${list}'

### rosetta load and fix
    #gnome-terminal -- bash -c 'rosetta_scripts.linuxgccrelease -nstruct 1 -parser:protocol rosetta_load.xml -include_current -include_sugars -ignore_unrecognized_res -out:path:all ./ -no_nstruct_label -overwrite -l ${list}'

    done

sleep 30s

for sub in sub_list_*
do
    rm $sub
done

for sub in sub_l_*
do
    rm $sub
done

for sub in process_*
do
    rm $sub
done

rm origin_list

#rosetta_scripts.linuxgccrelease -parser:protocol relax_single_sugar.xml -out:path:all ./ -out:prefix relax_ -out:file:scorefile relax_score.sc @sugar.opt -holes:dalphaball /home/tm21372/Rosetta/main/source/external/DAlpahBall/DAlphaBall.gcc -s
