#ifndef UNIT_H_
#define UNIT_H_

typedef struct unit_s
/* This class defines Leabra unit objects. */

/* unit is a handle class so that its methods and those of layer objects
   can modify the properties of their units. For example, if it weren't
   a handle class then 'lay' in the method clamped_cycle(lay,input) of
   the layer class would be a layer object with indepenent copies of the
   unit objects. */
{
  float act;         /* "firing rate" of the unit */
  float avg_ss;      /* super short-term average of act */
  float avg_s;       /* short-term average of act */
  float avg_m;       /* medium-term average of act */
  float avg_l;       /* long-term average of act */
  float net;         /* net input. Asymptotically approaches net_raw (see cycle). */
  float v_m;         /* membrane potential */
  float vm_eq;       /* a version of v_m that doesn't reset with spikes */
  float adapt;       /* adaptation, as in the AdEx model */
  float spike;       /* a flag that indicates spiking threshold was crossed */

  float net_dt;      /* time step constant for update of 'net' */
  float integ_dt;    /* time step constant for integration of cycle dynamics */
  float vm_dt;       /* time step constant for membrane potential */
  float l_dn_dt;     /* time step constant for avg_l decrease */
  float adapt_dt;    /* time step constant for adaptation */
  float ss_dt;       /* time step for super-short average */
  float s_dt;        /* time step for short average */
  float m_dt;        /* time step for medium-term average */
  float avg_l_dt;    /* time step for long-term average */
  float avg_l_max;   /* max value of avg_l */
  float avg_l_min;   /* min value of avg_l */
  float e_rev_e;     /* excitatory reversal potential */
  float e_rev_i;     /* inhibitory reversal potential */
  float e_rev_l;     /* leak reversal potential */
  float gc_l;        /* leak conductance */
  float thr;         /* normalized "rate threshold" */
  float spk_thr;     /* normalized spike threshold */
  float vm_r;        /* reset membrane potential after spike */
  float vm_gain;     /* gain that voltage produces on adaptation */
  float spike_gain;  /* effect of spikes on adaptation */
  float l_up_inc;    /* increase in avg_l if avg_m has been 'large' */

  float rel_avg_l;		/* value of avg_l relative to its max and min (for XCAL) */
} unit;

unit*  unit_ctor(unit *u);
void   unit_cycle(unit *u, float net_raw, float gc_i);
void   unit_clamped_cycle(unit *u, float input);
void   unit_updt_avg_l(unit *u);
float unit_get_rel_avg_l(unit *u);
void   unit_reset(unit *this);
float unit_nxx1(float points);
void   unit_free_nxx1();


#endif /* UNIT_H_ */
