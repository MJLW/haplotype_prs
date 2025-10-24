#ifndef SNP_H
#define SNP_H
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <htslib/faidx.h>


#define BUFFER_SIZE 2048
#define SEPARATOR '\t'

#define UNMATCHED 1

enum ColumnOrder {
    CHR,
    POS,
    EFFECT,
    OTHER,
    AF,
    BETA
};

typedef struct SNP {
    int error;
    char chr[6];
    int64_t pos;
    char effect, other;
    float af, beta;
} SNP;


int snp_parse(const char buffer[BUFFER_SIZE], SNP *out_snp);

int snp_match_reference(SNP *snp, faidx_t *fai);

void snp_format(const SNP snp, char *line);

void snp_write(FILE *output, const SNP snp);

#endif
