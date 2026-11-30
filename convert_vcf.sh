#!/bin/bash

if [ -z "$1" ]; then
    echo "Usage: $0 <vcf_basename>"
    exit 1
fi

NAME="$1"

~/relate/bin/RelateFileFormats \
    --mode ConvertFromVcf \
    --haps "${NAME}.haps" \
    --sample "${NAME}.sample" \
    -i "${NAME}"
