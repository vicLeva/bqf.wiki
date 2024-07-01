
All figures and experiments were done / computed on the Genouest Cluster on a node with 4x8cores Xeon E5-2660 2,20 GHz with 128 GB of memory.

+ python 3.9.5
+ KMC 2.3.0
+ cmake 3.21.3
+ gcc 11.2.0
+ BQF 1.0.0

## Datasets
Datasets from [Tara Oceans project](https://fondationtaraocean.org/en/home/) :

-  station `11SUR1QQSS11` : https://www.ebi.ac.uk/ena/browser/view/SAMEA2656955?show=reads 
     * *sea-water34M*
     * Download link : [ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR172/ERR1726642/AHX_ACXIOSF_6_1_C2FGHACXX.IND4_clean.fastq.gz](ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR172/ERR1726642/AHX_ACXIOSF_6_1_C2FGHACXX.IND4_clean.fastq.gz)
     * fastq 7.7GB (34,600,268 reads)
     * 257,016,830 32-mers
     * 346,639,777 19-mers (3526s to query 1B 32mers, 16 FPs)

- station `84SUR0QQSS11` : https://www.ebi.ac.uk/ena/browser/view/SAMEA2657033?show=reads
    * *sea-water143M* 
    * Download link : [ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR599/ERR599283/AHX_ATRIOSF_7_1_C0URMACXX.IND4_clean.fastq.gz](ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR599/ERR599283/AHX_ATRIOSF_7_1_C0URMACXX.IND4_clean.fastq.gz)
    * fastq 33GB (143,308,025 reads)
    * 1,203,485,900 32-mers
    * 1,492,454,690 19-mers

Datasets from [Holopig project](https://holoflux.hub.inrae.fr/thematiques/animal/projet-exploratoire-holopig-2020-2021) ([see also](https://faseb.onlinelibrary.wiley.com/doi/full/10.1096/fj.202301182R)):

- pig microbiota Pacbio sequencing data 
    * *gut* 
    * Download link : [https://ng6.toulouse.inra.fr/fileadmin/data_seqoccin/analyze/af80b3c73/m64122_220509_072836.hifi_reads.fastq.gz](https://ng6.toulouse.inra.fr/fileadmin/data_seqoccin/analyze/af80b3c73/m64122_220509_072836.hifi_reads.fastq.gz)
    * fastq 42GB (12,990,880 reads)
    * 475,347,784 32-mers
    * 420,574,931 19-mers


## Protocols

### Results

#### Datasets preparation - KMC

Data to index :

``` bash 
kmc -k [19,32] -m24 -ci2 -v XX.fastq XX.res kmc_working_dir
kmc_tools dump XX.res XX_counted
rm XX.res.kmc_*
```

Data to query :
+ Positive Queries : the first 30M reads of the raw dataset which are then cleaned up (reads < 32nts removed, non nucleotidic character), ~50.000 reads removed for each file
``` bash 
awk 'NR%4==2 && NR<=120000000 {print ">Seq"++i"\n"$0}' XX.fastq > XX.fasta
```
+ Negative Queries : 100M random reads generated through a python script, every one being between 80 and 120 nucleotides long. As there can be false positive only with z>0, all negative queries have been done once with z=0 to check that no randomly generated sequence is originally present in the indexed dataset.

#### BQF
https://github.com/vicLeva/bqf

For dataset XX
+ Building index

``` bash 
bqf/build/bin/bqf build -q 30 -c 5 -k 32 -z 13 -i XX_counted -o bqf_XX
```

+ Query index, has been done in a `.cpp` file using the BQF library

``` cpp
#include "bqf_ec.hpp"
#include <chrono>

void experimentA(){
	Bqf_ec bqf = Bqf_ec::load_from_disk("bqf_XX");
	
	auto ttot = std::chrono::high_resolution_clock::now(); //timer pos queries
	
	std::ifstream infile("XX_reads.fasta");
	std::string seq;
	
	while (!infile.eof()) {
        std::getline(is, seq);  // skip first header line
        std::getline(is, seq);

        bqf.query(seq)
    }
	
	std::cout << to_string( std::chrono::duration<double, std::milli>( std::chrono::high_resolution_clock::now() - ttot ).count()) << " ms for pos queries\n";
	
	ttot = std::chrono::high_resolution_clock::now(); //timr neg queries
	
	std::ifstream infile2("neg_reads.fasta");
	
	while (!infile2.eof()) {
        std::getline(is, seq);  // skip first header line
        std::getline(is, seq);

        bqf.query(seq)
    }
	
	std::cout << to_string( std::chrono::duration<double, std::milli>( std::chrono::high_resolution_clock::now() - ttot ).count()) << " ms for neg queries\n";
}

int main(int argc, char** argv) {
	experimentA();
}
```


#### CQF

experiments available on this repo : [https://github.com/vicLeva/spatlab_cqf_modified](https://github.com/vicLeva/spatlab_cqf_modified)

#### Bifrost 

experiments available on this repo : [https://github.com/vicLeva/bifrost_modified](https://github.com/vicLeva/bifrost_modified)

#### SSHash 

experiments available on this repo : [https://github.com/vicLeva/sshash_modified](https://github.com/vicLeva/sshash_modified)

#### CBF 

experiments available on this repo : [https://github.com/vicLeva/cbf_fimpera_modified](https://github.com/vicLeva/cbf_fimpera_modified)

#### Hashtable

experiments available on this repo : [https://github.com/vicLeva/hashtable_for_bqf](https://github.com/vicLeva/hashtable_for_bqf)

### FP rate evolution figure

Empirical study of false positive rate depending on z (difference between k and s)

+ k = 32
+ count (k-z)-mers in dataset B for z $\in [0,22]$ 
+ build BQF on counted (k-z)-mers
+ query random 32-mers (1 billion, randomly generated but all absent with z=0) and comput fprate (nb_present / 1.000.000.000)

Scripts :

``` bash
#!/bin/bash

highest_power() {
    n=$1
    pow=0

    while [ $((2**pow * 95 / 100)) -lt $((n)) ]; do
        ((pow++))
    done

    echo $pow
}

source /local/env/envcmake-3.21.3.sh
source /local/env/envgcc-11.2.0.sh
source /local/env/envkmc-2.3.0.sh
source /local/env/envpython-3.9.5.sh

python3 gen_1B_random_kmers.py neg_queries.fasta

for z in {0..22}; do #0..22
    echo "z = $z"
    k=$((32 - z))
    
    echo " === kmc step === "
    kmc -k"$k" -m24 -ci1 -v B.fastq B.res kmc_working_dir
    kmc_tools dump B.res B_"$k"_counted
    rm B.res.kmc_*

    int_n=$(wc -l < B_"$k"_counted)
    q=$(highest_power $int_n)

    echo " === building bqf === "
    build/bin/bqf build -q "$q" -c 5 -k 32 -z "$z" -i B_"$k"_counted -o bqf_tmp

    echo " === queries for fp === "
    build/bin/quicktests

    echo " === rm counted kmers & bqf === "
    rm B_"$k"_counted
    rm bqf_tmp

done
```

and `.cpp` script for each z:

```cpp
  Bqf_ec bqf = Bqf_ec::load_from_disk("/scratch/vlevallois/bqf_tmp");
    
  std::ifstream infile("neg_queries.fasta");
  std::string kmer;
  uint64_t nb_fp = 0;

  while (infile >> kmer) {
      if (bqf.query(kmer).minimum > 0){
        nb_fp ++;
      }
  }
  
  std::cout << "nb FP over 1billion neg queries : " << nb_fp << "\n";
```