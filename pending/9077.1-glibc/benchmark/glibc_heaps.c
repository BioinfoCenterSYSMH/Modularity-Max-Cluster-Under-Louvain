#include <malloc.h>
#include <stdio.h>
#include <string.h>
#include <Rinternals.h>
// Diagnostics before/after the timed call in the disposable test process only.
SEXP count_glibc_heaps(void) {
    FILE *f=tmpfile();
    if(!f) Rf_error("tmpfile failed");
    if(malloc_info(0,f)!=0){fclose(f);Rf_error("malloc_info failed");}
    rewind(f);char line[512];int n=0;
    while(fgets(line,sizeof(line),f))if(strstr(line,"<heap nr="))++n;
    fclose(f);return Rf_ScalarInteger(n);
}
