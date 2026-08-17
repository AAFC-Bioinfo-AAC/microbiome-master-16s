#!/bin/bash

# Check if required databases are present for pipeline execution or download before proceeding

#echo " "                                                               
#echo ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
#echo ">>>>>>                                                                                   >>>>>>" 
#echo ">>>>>>                          This is Microbiome Master v.0.2                           >>>>>>"
#echo ">>>>>>                                                                                   >>>>>>"                               
#echo ">>>>>>             Developed by the Microbial Ecology Group (AAFC-Harrow)                >>>>>>"  
#echo ">>>>>>            https://bitbucket.org/product NEED TO UPDATE THIS LINK                 >>>>>>"
#echo ">>>>>>                                                                                   >>>>>>"           
#echo ">>>>>> Suggestions or issues should be sent to Brent Seuradge <brent.seuradge@agr.gc.ca> >>>>>>"
#echo ">>>>>>                                                                                   >>>>>>" 
#echo ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
#echo " " 

### FOR NEW UNITE VERSIONS; UPDATE THESE PARAMTERS

CURRENT_LINK="https://ftp.microbio.me/greengenes_release/2024.09/"
CURRENT_VER="v2"
CURRENT_DATE="2024-09-26"
CURRENT_FILE_FNA="2024.09.seqs.fna.qza"
CURRENT_NAME_FNA="2024.09.seqs.fna"
CURRENT_FILE_TAX="2024.09.taxonomy.asv.tsv.qza"
CURRENT_NAME_TAX="2024.09.taxonomy.asv.tsv"

echo "[DB_DOWNLOAD] Checking for GreenGenes $CURRENT_VER ($CURRENT_DATE) QIIME2 database artefacts"

# QIIME2 GreenGenes fasta files

if test -f "ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_FILE_FNA"
then
    md5sum ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_FILE_FNA > ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_NAME_FNA.md5
    if md5sum --status -c ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_NAME_FNA.md5; then
        echo "[DB_DOWNLOAD] QIIME2 GreenGenes $CURRENT_VER ($CURRENT_DATE) taxonomy fasta training set present (md5sum validated)."
    else
        echo "[DB_DOWNLOAD] QIIME2 GreenGenes $CURRENT_VER ($CURRENT_DATE) fasta training set present but errors detected. Please redownload the database files to prevent downstream issues."
    fi
else 
    echo "[DB_DOWNLOAD] No QIIME2 GreenGenes $CURRENT_VER ($CURRENT_DATE) fasta training set present. Downloading in order to proceed with snakemake."
    mkdir -p ref/qiime2/greengenes/$CURRENT_VER
    wget -O "ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_FILE_FNA" "$CURRENT_LINK/$CURRENT_FILE_FNA" --no-check-certificate
    md5sum ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_FILE_FNA > ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_NAME_FNA.md5
    if md5sum --status -c ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_NAME_FNA.md5; then
        echo "[DB_DOWNLOAD] Download successful (md5sum validated)"
    else
        echo "[DB_DOWNLOAD] Download unsuccessful (md5sum not validated; please re-try downloading)"
    fi
fi

# QIIME2 GreenGenes taxonomy files

if test -f "ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_FILE_TAX"
then
    md5sum ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_FILE_TAX > ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_NAME_TAX.md5
    if md5sum --status -c ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_NAME_TAX.md5; then
        echo "[DB_DOWNLOAD] QIIME2 GreenGenes $CURRENT_VER ($CURRENT_DATE) taxonomy labels training set present (md5sum validated)."
    else
        echo "[DB_DOWNLOAD] QIIME2 GreenGenes $CURRENT_VER ($CURRENT_DATE) taxonomy training set present but errors detected. Please redownload the database files to prevent downstream issues."
    fi
else 
    echo "[DB_DOWNLOAD] No QIIME2 GreenGenes $CURRENT_VER ($CURRENT_DATE) taxonomy training set present. Downloading in order to proceed with snakemake."
    mkdir -p ref/qiime2/greengenes/$CURRENT_VER
    wget -O "ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_FILE_TAX" "$CURRENT_LINK/$CURRENT_FILE_TAX" --no-check-certificate
    md5sum ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_FILE_TAX > ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_NAME_TAX.md5
    if md5sum --status -c ref/qiime2/greengenes/$CURRENT_VER/$CURRENT_NAME_TAX.md5; then
        echo "[DB_DOWNLOAD] Download successful (md5sum validated)"
    else
        echo "[DB_DOWNLOAD] Download unsuccessful (md5sum not validated; please re-try downloading)"
    fi
fi


