/* FastGA 1.2's alignment scoring (align.c, New_Align_Spec) and FAtoGDB's base frequencies, as
   the oracle for mmat's src/align/spec.rs. Built against FastGA's own source by
   bench/fastga_spec.sh, which also writes the cases. Reads cases on stdin, one a line:

     NAME F0 F1 F2 F3 AVE_CORR      frequencies of a, c, g, t as f32 bit patterns (8 hex digits)
                                    and ave_corr as an f64 bit pattern (16 hex digits)
     NAME gdb PATH AVE_CORR         the frequencies FastGA reads from the genome database PATH
                                    (a .1gdb made by FAtoGDB)

   and prints, for each, a tab-separated line: NAME, the four f32 bit patterns, the ave_corr bit
   pattern, ave_path, SCORE[0x7fff] (15 matches) and SCORE[0] (15 mismatches), 1 if
   New_Align_Spec warned (bias capped), and the FNV-1a 64 hashes of SCORE and of TABLE (32,768
   int16 each, as little-endian bytes, index order). */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include "gene_core.h"
#include "GDB.h"
#include "align.h"

typedef struct   //  align.c's private _Align_Spec (v1.2), to read ave_path and the tables
  { double ave_corr;
    int    trace_space;
    int    reach;
    float  freq[4];
    int    ave_path;
    int16 *score;
    int16 *table;
  } Spec;

static uint64_t fnv(int16 *x, int n)
{ uint64_t h = 0xcbf29ce484222325ull;
  for (int i = 0; i < n; i++)
    { uint16_t v = (uint16_t) x[i];
      h = (h ^ (v & 0xff)) * 0x100000001b3ull;
      h = (h ^ (v >> 8)) * 0x100000001b3ull;
    }
  return h;
}

static uint32_t fbits(float f)  { uint32_t u; memcpy(&u,&f,4); return u; }
static float    bitsf(uint32_t u) { float f; memcpy(&f,&u,4); return f; }

int main(int argc, char *argv[])
{ char line[4096], name[1024], f[4][1024], ac[64];

  (void) argc;
  Prog_Name = Strdup(argv[0],"");
  while (fgets(line,sizeof(line),stdin) != NULL)
    { float    freq[4];
      double   ave_corr;
      uint64_t acb;
      int      n;

      n = sscanf(line,"%1023s %1023s %1023s %1023s %1023s %63s",name,f[0],f[1],f[2],f[3],ac);
      if (n == 4 && strcmp(f[0],"gdb") == 0)
        { GDB gdb;
          if (Read_GDB(&gdb,f[1]) < 0)
            { fprintf(stderr,"cannot read %s\n",f[1]);
              exit (1);
            }
          memcpy(freq,gdb.freq,sizeof(freq));
          Close_GDB(&gdb);
          acb = strtoull(f[2],NULL,16);
        }
      else if (n == 6)
        { for (int i = 0; i < 4; i++)
            freq[i] = bitsf((uint32_t) strtoul(f[i],NULL,16));
          acb = strtoull(ac,NULL,16);
        }
      else
        { fprintf(stderr,"bad line: %s",line);
          exit (1);
        }
      memcpy(&ave_corr,&acb,8);

      //  New_Align_Spec warns on stderr when it caps the bias: catch it
      char  *msg = NULL;
      size_t len = 0;
      FILE  *err = stderr;
      stderr = open_memstream(&msg,&len);
      Spec *s = (Spec *) New_Align_Spec(ave_corr,100,freq,0);
      fflush(stderr);
      fclose(stderr);
      stderr = err;

      printf("%s\t%08x\t%08x\t%08x\t%08x\t%016llx\t%d\t%d\t%d\t%d\t%016llx\t%016llx\n",
             name,fbits(freq[0]),fbits(freq[1]),fbits(freq[2]),fbits(freq[3]),
             (unsigned long long) acb,s->ave_path,s->score[0x7fff],s->score[0],len > 0,
             (unsigned long long) fnv(s->score,0x8000),(unsigned long long) fnv(s->table,0x8000));
      free(msg);
      Free_Align_Spec((Align_Spec *) s);
    }
  return (0);
}
