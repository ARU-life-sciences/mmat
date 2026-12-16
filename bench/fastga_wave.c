/* FastGA's local aligner (align.c, Local_Alignment with its forward and reverse waves; 1.5.2 since
   2026-12-16, which gives 1.2's answers on the 300 cases of tests/data/align/fastga_wave.tsv), as
   the oracle for mmat's src/align/wave.rs. Built against FastGA's own source by
   bench/fastga_wave.sh; bench/fastga_wave.py writes the cases. Reads cases on stdin, each as
   two FASTA records with one-line sequences:

     >NAME,ACOMP,LOW,HGH,ANTI,LBORD,HBORD,F0,F1,F2,F3,AVE_CORR
     A                               as stored: with ACOMP 1 it is complemented first, as
     >NAME.b                         FastGA does for the reverse strand
     B

   F0..F3 are the a c g t frequencies as f32 bit patterns and AVE_CORR an f64 bit pattern (as
   in fastga_spec.c). Each sequence sits in a buffer of exactly its length plus the two 4s
   FastGA's Get_Contig puts around a contig, so an AddressSanitizer build reports any read
   beyond them, except that A's has one byte more, a base (0): FastGA 1.2's forward_wave could
   read one past A's closing 4 (FG-22, notes/fastga_review.md; 1.5 starts inside A), where
   FastGA's buffer holds what an earlier contig left, nearly always a base. A sequence line may go on after a '|' with the bases its
   buffer holds after its closing 4 (in place of A's extra byte): what earlier contigs left
   there, which align.c reads from a tube that starts past a contig's end (FG-24). One
   Work_Data serves every case, as one serves a thread in FastGA. Prints, for
   each case, a tab-separated line: NAME, abpos, aepos, bbpos, bepos, diffs, the trace length
   and the trace (comma-separated, or - when empty) of the A path, which is all FastGA keeps. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <signal.h>
#include <unistd.h>

#include "gene_core.h"
#include "align.h"

//  A case may never end, or crash (FG-23): after WAVE_ALARM seconds (default 60) on one case
//  the driver says so and exits with status 3; the case is the last named on stderr, and
//  fastga_wave.sh starts it again from the next. A run that ends without "fastga_wave: done"
//  crashed (a sanitizer build may exit 0 on SEGV).

static void timed_out(int sig)
{ static const char m[] = "fastga_wave: timed out\n";
  (void) sig;
  write(2, m, sizeof(m) - 1);
  _exit(3);
}

#ifndef STALE
#define STALE 0   //  the byte after A's closing 4 (FG-22); -DSTALE=4 for the rare other case
#endif

static char base_code(char c)
{ switch (c)
    { case 'A': case 'a': return 0;
      case 'C': case 'c': return 1;
      case 'G': case 'g': return 2;
      case 'T': case 't': return 3;
      default:
        fprintf(stderr, "fastga_wave: not a base: %c\n", c);
        exit(1);
    }
}

static char *seq_buffer(char *line, int *len, int stale)
{ int   n = (int) strcspn(line, "|\r\n");
  int   t = line[n] == '|' ? (int) strcspn(line + n + 1, "\r\n") : -1;
  char *b = malloc(n + 2 + (t >= 0 ? t : stale));
  if (b == NULL)
    { fprintf(stderr, "fastga_wave: out of memory\n");
      exit(1);
    }
  b[0] = 4;
  for (int i = 0; i < n; i++)
    b[i+1] = base_code(line[i]);
  b[n+1] = 4;
  if (t >= 0)
    for (int i = 0; i < t; i++)
      b[n+2+i] = base_code(line[n+1+i]);
  else if (stale)
    b[n+2] = STALE;
  *len = n;
  return b;
}

int main(void)
{ char      *head = NULL, *aline = NULL, *bhead = NULL, *bline = NULL;
  size_t     hcap = 0, acap = 0, bhcap = 0, bcap = 0;
  Work_Data *work = New_Work_Data();
  Align_Spec *spec = NULL;
  uint32_t   sf[4] = {0, 0, 0, 0};
  uint64_t   sc = 0;
  double     secs = 0;   //  time in Local_Alignment, printed at the end with WAVE_TIME set
  int        ncase = 0;
  int        limit = getenv("WAVE_ALARM") != NULL ? atoi(getenv("WAVE_ALARM")) : 60;

  signal(SIGALRM, timed_out);

  while (getline(&head, &hcap, stdin) > 0)
    { char     name[256];
      int      acomp, low, hgh, anti, lbord, hbord, alen, blen;
      uint32_t f[4];
      uint64_t c;

      if (getline(&aline, &acap, stdin) <= 0 || getline(&bhead, &bhcap, stdin) <= 0
                                             || getline(&bline, &bcap, stdin) <= 0)
        { fprintf(stderr, "fastga_wave: truncated case\n");
          return 1;
        }
      for (char *p = head; *p; p++)
        if (*p == ',')
          *p = ' ';
      if (sscanf(head, ">%255s %d %d %d %d %d %d %x %x %x %x %lx", name, &acomp, &low, &hgh,
                 &anti, &lbord, &hbord, &f[0], &f[1], &f[2], &f[3], &c) != 12)
        { fprintf(stderr, "fastga_wave: bad case line: %s", head);
          return 1;
        }
      if (spec == NULL || memcmp(f, sf, sizeof(f)) != 0 || c != sc)
        { float  freq[4];
          double corr;
          if (spec != NULL)
            Free_Align_Spec(spec);
          memcpy(freq, f, sizeof(f));
          memcpy(&corr, &c, sizeof(c));
          spec = New_Align_Spec(corr, 100, freq, 0);
          memcpy(sf, f, sizeof(f));
          sc = c;
        }

      // the case's name on stderr, so a sanitizer's report can be put down to its case
      fprintf(stderr, "case %s\n", name);
#ifdef EXACT_A
      char *abuf = seq_buffer(aline, &alen, 0);   //  for a sanitizer to see FG-22's read
#else
      char *abuf = seq_buffer(aline, &alen, 1);
#endif
      char *bbuf = seq_buffer(bline, &blen, 0);
      Alignment align;
      Path      path;
      memset(&path, 0, sizeof(path));
      align.path  = &path;
      align.aseq  = abuf + 1;
      align.bseq  = bbuf + 1;
      align.alen  = alen;
      align.blen  = blen;
      align.flags = acomp ? ACOMP_FLAG : 0;
      if (acomp)
        Complement_Seq(align.aseq, alen);

      struct timespec t0, t1;
      clock_gettime(CLOCK_MONOTONIC, &t0);
      alarm(limit);
      if (Local_Alignment(&align, work, spec, low, hgh, anti, lbord, hbord) != 0)   //  1.5: 0 on success (1.2: a Path *)
        { fprintf(stderr, "fastga_wave: Local_Alignment failed on %s\n", name);
          return 1;
        }
      alarm(0);
      clock_gettime(CLOCK_MONOTONIC, &t1);
      secs += (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
      ncase += 1;
      printf("%s\t%d\t%d\t%d\t%d\t%d\t%d\t", name, path.abpos, path.aepos, path.bbpos,
             path.bepos, path.diffs, path.tlen);
      uint16 *t = (uint16 *) path.trace;
      if (path.tlen == 0)
        putchar('-');
      for (int i = 0; i < path.tlen; i++)
        printf(i ? ",%u" : "%u", t[i]);
      putchar('\n');
      fflush(stdout);   //  so a timed-out run keeps the answers before it
      free(abuf);
      free(bbuf);
    }
  if (getenv("WAVE_TIME") != NULL)
    fprintf(stderr, "fastga_wave: %d cases, %.3f s in Local_Alignment\n", ncase, secs);
  fprintf(stderr, "fastga_wave: done\n");   //  so a crash is not taken for the end
  return 0;
}
