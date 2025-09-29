#ifndef NETWORK_H_
#define NETWORK_H_

#include <stdint.h>

#include "layer.h"

typedef struct network_s
/* This class defines Leabra 'network' objects 
   At this point, the net input is being scaled assuming that if two 
   layers are connected, there is full connectivity. */
{
  layer *layers;        /* The layers in the network */
  float **connections; /* If layer j sends projections to layer i, then
			   connections(i,j) = c > 0; 0 otherwise. c specifies 
			   the relative strength of that connection with 
			   respect to the other projections to layer i. */
  uint32_t n_lays;      /* number of layers (number of objects in 'layers') */
  uint32_t n_units;     /* total number of units in the network */
  float lrate;         /* learning rate for XCAL */

  float avg_l_lrn_max; /* max amount of "BCM" learning in XCAL */
  float avg_l_lrn_min; /* min amount of "BCM" learning in XCAL */
  float m_in_s;        /* proportion of medium to short term avgs. in XCAL */
  float m_lrn;         /* proportion of error-driven learning in XCAL */
  float d_thr;         /* threshold for XCAL "check mark" function */
  float d_rev;         /* reversal value for XCAL "check mark" function */
  float off;           /* 'offset' in the SIG function for contrast enhancement */
  float gain;          /* gain in the SIG function for contrast enhancement */

  float m1;            /* the slope in the left part of XCAL's "check mark" */
} network;

network* network_ctor(network *this, uint32_t n_lay, uint32_t dim_layers[][2], float **connections, float ****w0);
void     network_dtor(network *this);
void     network_cycle(network *this, float **inputs, float clamp_inp);
void     network_XCAL_learn(network *this);
void     network_updt_long_avgs(network *this);
float   network_get_m1(network *this);
void     network_xcal(network *this, uint32_t nr, uint32_t ns, float **x, float **th, float **xcal);
void     network_reset(network *this);
void     network_set_weights(network *net, float **w);
void     network_get_weights(network *net);

#endif /* NETWORK_H_ */
