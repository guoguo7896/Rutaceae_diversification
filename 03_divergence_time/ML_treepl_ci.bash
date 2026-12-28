#!/bin/bash

# dating procedures
action=$1

# step 1
if [[ $action == "fj" ]]; then
mkdir Rutaceae_ALN/
nohup raxmlHPC -f j -b $RANDOM -O -# 500 -s Rutaceae_supermatrix.fasta -m GTRGAMMA -w path/Rutaceae_ALN -n Ru_bs_aln > Rutaceae100BS_ALN_log.txt &
fi

# step 2
if [[ $action == "fe" ]]; then
mkdir Rutaceae_tree/
for ((i=0; i<=499; i++)); do
nohup raxmlHPC -f e -T 2 -t RAxML_bestTree.tree -s path/Rutaceae_ALN/Rutaceae_supermatrix.fasta.BS${i} -m GTRGAMMA -w path/Rutaceae_tree/ -n ${i}.tre >Ru${i}.out &
done
fi
# step 3 
if [[ $action == "reroot" ]]; then
mkdir -p Rutaceae_tree/BStree/ &&
cd Rutaceae_tree/
OG=$(cat outgroup.txt|fmt|sed 's/ /,/g')
for i in {0..499}; do 
	pxrr -t ./RAxML_result.${i}.tre -g $OG >path/Rutaceae_tree/BStree/backbone_bs.${i}.tre
done
fi

# step 3.2 
if [[ $action == "reroot1OG" ]]; then
cd Rutaceae_tree/
for i in {0..499}; do 
	pxrr -t ./RAxML_result.${i}.tre -g Ailanthus_altissima >path/Rutaceae_tree/BStree1OG/Rutaceae_backbone_bs.${i}.tre
done
fi

# step 4 cross validation
if [[ $action == "cv" ]]; then
  mkdir -p tree_dating/
   for (( i=0; i<=499; i++ )); do 
   mkdir -p tree_dating/BSTree${i}
  cp ./Rutaceae_tree/BStree1OG/Rutaceae_backbone_bs.${i}.tre ./tree_dating/BSTree${i}    
    # modify treePL configure file from ML tree folder with mrca tips from each tree
sed -e "s/treefile = RAxML_bootstrap.Rutaceae.tree/treefile = Rutaceae_backbone_bs.${i}.tre/g" \
      -e "s/outfile = Rutaceae_cv.txt/outfile = Rutaceae_backbone_bs.${i}cv.txt/g" \
	  -e "s/cvoutfile = cv_bs.out/cvoutfile = Rutaceae_cv_bs${i}.out/g" \
      ./tree_dating/Rutaceae_cv.config > ./tree_dating/BSTree${i}/Rutaceae_BS${i}_cv.config
	  
	  cd ./tree_dating/BSTree${i} && \
nohup treePL Rutaceae_BS${i}_cv.config > Rutaceae_BS${i}_cv.log &
  done
fi


# step 5 prime
if [[ $action == "prime" ]]; then
  cd tree_dating/
	for (( i=0; i<=499; i++ )); do
	(cd BSTree${i}/
      echo "Changed directory to $(pwd)"
		# smallest chisq is the best sm
		sm=$(sort -g -k3,3 -t " " Rutaceae_cv_bs${i}.out|head -1|cut -f2 -d' '|sed 's/(//g;s/)//g')
		cp Rutaceae_BS${i}_cv.config Rutaceae_BS${i}_prime.config
		sed -i "s/smooth = 0.1/smooth = $sm/g;s/cv/prime/g;s/checkconstraints/#checkconstraints/g" Rutaceae_BS${i}_prime.config

		nohup treePL Rutaceae_BS${i}_prime.config >Rutaceae_BS${i}_prime.log &)
	done
fi


# step 6 date
if [[ $action == "date" ]]; then
	cd tree_dating/
	for (( i=0; i<=499; i++ )); do 
		(cd BSTree${i}/
      echo "Changed directory to $(pwd)"
		cp Rutaceae_BS${i}_prime.config Rutaceae_BS${i}_date.config 
		sed -i '/primeoutfile = Rutaceae_prime_bs'"${i}"'.out/d' Rutaceae_BS${i}_date.config
		sed -i "s/primeoutfile/outfile/g;s/prime/date/g" Rutaceae_BS${i}_date.config
		echo -e "log_p\n" >>Rutaceae_BS${i}_date.config
		#grep -A6 "PLACE " treePL_prime*.out|sed '/PLACE /d' >>Rutaceae_BS${i}_date.config
		grep -A6 "PLACE " Rutaceae_BS${i}_prime.log|sed '/PLACE /d' >>Rutaceae_BS${i}_date.config
		nohup treePL Rutaceae_BS${i}_date.config >Rutaceae_BS${i}_date.log &)
	done
fi

# step 6 cat
if [[ $action == "cat" ]]; then
cd tree_dating/
output_file="Rutaceae_500dates.txt"
> "$output_file"
for (( i=0; i<=499; i++ )); do
    cat "BSTree${i}/Rutaceae_backbone_bs.${i}date.txt" >> "$output_file"
done

echo "All dates have been concatenated into '$output_file'."
fi