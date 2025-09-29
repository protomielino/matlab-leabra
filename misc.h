#ifndef MISC_H_
#define MISC_H_

#include <stdlib.h>
#include <stddef.h>
#include <stdint.h>
#include <math.h>

#include "matrix_array.h"

#define X 0
#define Y 1
#define Z 2
#define W 3

#define ARRAY_SIZE(x) (sizeof(x)/sizeof(x[0]))
#define RNDF(from,to) ((float)(rand() / (float)RAND_MAX) * ((float)(to) - (float)(from)) + (float)(from))
#define RNDI(from,to) (rand() % ((((to) - (from)) + (from))+1))

#define MODF(x,y,r)				\
  do {						\
    if ((x) == 0.0) {				\
      r = 0.0;					\
    } else {					\
      r = fmod((x), (y));			\
      if (r == 0.0) {				\
	r = 0.0;				\
      } else {					\
	if ((x) < 0.0) {			\
	  r += (y);				\
	}					\
      }						\
    }						\
  } while(0)


#endif /* MISC_H_ */
