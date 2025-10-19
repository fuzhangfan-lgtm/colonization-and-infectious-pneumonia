export PATH=/ifs1/User/yangbinVM/02.Software/miniconda3/bin:$PATH

input=$1
name=$2

Rscript /ifs1/User/yangbinVM/04.Pipeline/RNAseq/scripts/changID.R $input $name

export PATH=/ifs1/User/yangbinVM/02.Software/miniconda3/envs/py27/bin:$PATH

#KEGG
/ifs1/User/yangbinVM/02.Software/miniconda3/envs/py27/bin/python2.7 /ifs1/User/yangbinVM/02.Software/kobas-3.0_py2/kobas-3.0/scripts/run_kobas.py -i ${name}_ENTREZID.txt -t id:ncbigene -s hsa -d K -o ${name}.kobas.KEGG.xls -k /ifs1/User/yangbinVM/02.Software/kobas-3.0_py2/kobas-3.0/ -v /ifs1/User/yangbinVM/02.Software/ncbi-blast-2.12.0/ -q /ifs1/User/yangbinVM/02.Software/kobas-3.0_py2/kobas-3.0/sqlite3/

perl /ifs1/User/yangbinVM/04.Pipeline/RNAseq/scripts/filter.pl ${name}.kobas.KEGG.xls > ${name}.kobas.KEGG.sign.xls

#Reactome
/ifs1/User/yangbinVM/02.Software/miniconda3/envs/py27/bin/python2.7 /ifs1/User/yangbinVM/02.Software/kobas-3.0_py2/kobas-3.0/scripts/run_kobas.py -i ${name}_ENTREZID.txt -t id:ncbigene -s hsa -d R -o ${name}.kobas.Reactome.xls -k /ifs1/User/yangbinVM/02.Software/kobas-3.0_py2/kobas-3.0/ -v /ifs1/User/yangbinVM/02.Software/ncbi-blast-2.12.0/ -q /ifs1/User/yangbinVM/02.Software/kobas-3.0_py2/kobas-3.0/sqlite3/

perl /ifs1/User/yangbinVM/04.Pipeline/RNAseq/scripts/filter.pl ${name}.kobas.Reactome.xls > ${name}.kobas.Reactome.sign.xls

#GO
/ifs1/User/yangbinVM/02.Software/miniconda3/envs/py27/bin/python2.7 /ifs1/User/yangbinVM/02.Software/kobas-3.0_py2/kobas-3.0/scripts/run_kobas.py -i ${name}_ENTREZID.txt -t id:ncbigene -s hsa -d G -o ${name}.kobas.GO.xls -k /ifs1/User/yangbinVM/02.Software/kobas-3.0_py2/kobas-3.0/ -v /ifs1/User/yangbinVM/02.Software/ncbi-blast-2.12.0/ -q /ifs1/User/yangbinVM/02.Software/kobas-3.0_py2/kobas-3.0/sqlite3/

perl /ifs1/User/yangbinVM/04.Pipeline/RNAseq/scripts/filter.pl ${name}.kobas.GO.xls > ${name}.kobas.GO.sign.xls

#/ifs1/User/yangbinVM/02.Software/miniconda3/envs/py27/bin/python2.7 /ifs1/User/yangbinVM/02.Software/kobas-3.0_py2/kobas-3.0/scripts/cluster.py -i ${name}.kobas.KEGG.sign.xls -o ${name}.kobas.clust -d P

#perl /ifs1/User/yangbinVM/04.Pipeline/RNAseq/scripts/format_clust.pl ${name}.kobas.clust > ${name}.kobas.cls.forplot

export PATH=/ifs1/User/yangbinVM/02.Software/miniconda3/bin:$PATH

Rscript /ifs1/User/yangbinVM/04.Pipeline/RNAseq/scripts/plot_kobas_kegg_bar_dot.R ${name}.kobas.KEGG.sign.xls ${name}

Rscript /ifs1/User/yangbinVM/04.Pipeline/RNAseq/scripts/plot_kobas_go_bar_dot.R ${name}.kobas.GO.sign.xls ${name}

Rscript /ifs1/User/yangbinVM/04.Pipeline/RNAseq/scripts/plot_kobas_reactome_bar_dot.R ${name}.kobas.Reactome.sign.xls ${name}


#Rscript /ifs1/User/yangbinVM/04.Pipeline/RNAseq/scripts/plot_kegg.R ${name}.kobas.cls.forplot ${name}

rm -rf *ENTREZID.txt
