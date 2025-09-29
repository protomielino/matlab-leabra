/* Include Files */
#include "mod.h"

/* Function Definitions */

/*
 * Arguments    : float x
 *                float y
 * Return Type  : float
 */
float b_mod(float x, float y)
{
  float r;
  if (x == 0.0) {
    r = 0.0;
  } else {
    r = fmod(x, y);
    if (r == 0.0) {
      r = 0.0;
    } else {
      if (x < 0.0) {
        r += y;
      }
    }
  }

  return r;
}
