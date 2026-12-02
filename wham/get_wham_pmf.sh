#!/bin/bash
#!/bin/bash
#SBATCH --job-name=wham
#SBATCH --output=%j.out
#SBATCH --error=%j.err
#SBATCH --ntasks=1

#mkdir wham
#cd wham
#mkdir dat_wham
#cd dat_wham
#cp ../../results/*_final.dat .
#for i in `seq 1 $1`;do /storage/scratch/lv87/lv87680/toolbox/string_scripts/convert_dat.py ${i}_final.dat > $i.dat;done; /storage/scratch/lv87/lv87680/toolbox/string_scripts/wham.exe > PMF_old_wham
#cd ..
cp /storage/scratch/lv87/lv87680/toolbox/string_scripts/get_meta.sh .
cp /storage/scratch/lv87/lv87680/toolbox/string_scripts/tau.py .
sed -i 's/_N_/'$1'/' get_meta.sh
sed -i 's/_N_/'$1'/' tau.py
bash get_meta.sh
/storage/scratch/lv87/lv87680/toolbox/wham-release-2.0.11/wham/wham/wham 0 10.20 150 0.000001 300 0 meta PMF 100 1 > out
