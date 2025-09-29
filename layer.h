#ifndef LAYER_H_
#define LAYER_H_

#include "unit.h"

typedef struct layer_s
/* This class defines Leabra 'layer' objects */
{
  unit *units;           /* an array with all the unit objects of the layer */
  float pct_act_scale;  /* The scaling factor for the outputs coming out from
			    THIS layer. Notice this is different from C++
			    version. Only updated with updt_long_avgs. */
  float acts_p_avg;     /* a time-averaged version of acts_avg. It is updated only
			    at the end of plus phases, so it is not a proper time
			    average. See updt_long_avgs. */
  float netin_avg;      /* average net input for all units during last cycle */
  float **wt;           /* An NxI weights matrix, where the n-th row has the current
			    wt values for all inputs coming to the n-th unit */
  float **ce_wt;        /* contrast-enhanced version of wt. ce_wt = SIG(wt). */
  int N;                 /* number of units */
  float fbi;            /* feedback inhibition */

  float ff;             /* gain for feedforward inhibition */
  float ff0;            /* threshold for feedforward inhibition */
  float fb;             /* gain for feedback inhibition */
  float fb_dt;          /* time step for fb inhibition (fb_tau=1.4) */
  float gi;             /* overall gain on inhibition */
  float avg_act_dt;     /* time step constant for updating acts_p_avg */

  float acts_avg;       /* average activity of all units */
} layer;

layer*	layer_ctor(layer *this, uint32_t *dims);
void	layer_dtor(layer *this);
void	layer_activities(layer *this, float *activities);
void	layer_scaled_acts(layer *this, float *scaled_acts);
void	layer_cycle(layer *lay, int n_inps, float *raw_inputs, float *ext_inputs);
void	layer_clamped_cycle(layer *this, float *input);
void	layer_averages(layer *this, float *avg_s, float *avg_m, float *avg_l);
void	layer_rel_avg_l(layer *this, float *rel_avg_l);
void	layer_updt_avg_l(layer *lay);
void	layer_updt_long_avgs(layer *obj);
void	layer_reset(layer *this);
float  layer_get_acts_avg(layer *this);

#endif /* LAYER_H_ */
