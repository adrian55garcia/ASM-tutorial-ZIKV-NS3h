#!/bin/bash
# Writes one MD input per string node (1.in ... N.in, each with a random seed)
# and the groupfile with one sander command line per node.
N=90
top=ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop
crd=initial_structures/ZikaNS3h-ssRNA-ATP-nvt-1476-reactants.rst7

rm -f group_file
for i in $(seq 1 $N); do
    sed "s/XXXXX/$RANDOM/" template > $i.in
    echo "-O -i $i.in -o $i.out -p $top -c $crd -r $i.rst -x $i.nc -inf $i.mdinfo" >> group_file
done
