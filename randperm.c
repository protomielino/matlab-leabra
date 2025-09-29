/* Include Files */
#include "randperm.h"
#include "mod.h"
#include "misc.h"

void randperm(int n, int k, float **order)
{
  int m;
  float i, j;
  float t;
  float selectedLoc;
  float nleftm1;
  float newEntry;
  unsigned int *hashTbl;
  float *link;
  float *val;
  float *loc;

  if (!(k == 0.0)) {
  	if (k >= n) {
  		(*order)[0] = 1.0;
  		for (m = 0; m < (int)(n - 1.0); m++) {
      	selectedLoc = RNDF(0, 1) * ((1.0 + (float)m) + 1.0);
      	j = floor(selectedLoc);
      	(*order)[(int)((1.0 + (float)m) + 1.0) - 1] = (*order)[(int)(j + 1.0) - 1];
      	(*order)[(int)(j + 1.0) - 1] = (1.0 + (float)m) + 1.0;
      }
    } else if (k >= n / 4.0) {
      t = 0.0;
      for (m = 0; m < (int)((k - 1.0) + 1.0); m++) {
        selectedLoc = k - (float)m;
        i = n - t;
        nleftm1 = selectedLoc / i;
        newEntry = RNDF(0, 1);
        while (newEntry > nleftm1) {
          t++;
          i--;
          nleftm1 += (1.0 - nleftm1) * (selectedLoc / i);
        }

        t++;
        selectedLoc = RNDF(0, 1) * ((float)m + 1.0);
        j = floor(selectedLoc);
        (*order)[m] = (*order)[(int)(j + 1.0) - 1];
        (*order)[(int)(j + 1.0) - 1] = t;
      }
    } else {
      hashTbl = calloc(k, sizeof(unsigned int));
      link = calloc(k, sizeof(float));
      val = calloc(k, sizeof(float));
      loc = calloc(k, sizeof(float));

      newEntry = 1.0;
      for (m = 0; m < (int)k; m++) {
        nleftm1 = n - (1.0 + (float)m);
        selectedLoc = RNDF(0, 1) * (nleftm1 + 1.0);
        selectedLoc = floor(selectedLoc);
        MODF(selectedLoc, k, i);
        i = 1.0 + i;
        j = hashTbl[(int)i - 1];
        while ((j > 0.0) && (loc[(int)j - 1] != selectedLoc)) {
          j = link[(int)j - 1];
        }

        if (j > 0.0) {
          (*order)[m] = val[(int)j - 1] + 1.0;
        } else {
        	(*order)[m] = selectedLoc + 1.0;
          j = newEntry;
          newEntry++;
          loc[(int)j - 1] = selectedLoc;
          link[(int)j - 1] = hashTbl[(int)i - 1];
          hashTbl[(int)i - 1] = (unsigned int)j;
        }

        if (1.0 + (float)m < k) {
          selectedLoc = hashTbl[(int)(1.0 + b_mod(nleftm1, k)) - 1];
          while ((selectedLoc > 0.0) && (loc[(int)selectedLoc - 1] != nleftm1)) {
            selectedLoc = link[(int)selectedLoc - 1];
          }

          if (selectedLoc > 0.0) {
            selectedLoc = val[(int)selectedLoc - 1];
          } else {
            selectedLoc = nleftm1;
          }

          val[(int)j - 1] = selectedLoc;
        }
      }

      free(loc);
      free(val);
      free(link);
      free(hashTbl);
    }
  }
}
