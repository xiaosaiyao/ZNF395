#!/bin/bash
#! -n 4
#! -N 1
#! --mem=16G
#! --qos=medium


cd $output_dir

findMotifsGenome.pl $ZNF395_O786 hg19 ZNF395_O786 -size given
findMotifsGenome.pl $ZNF395_A498 hg19 ZNF395_A498 -size given


