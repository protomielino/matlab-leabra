#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdint.h>

#include "layer.h"
#include "unit.h"

layer* layer_ctor(layer *this, uint32_t *dims)
{
    int i;
    /* dims = dimensioni del layer: [rows,columns]
     * wt must be provided by the network. */

    this->ff = 1;             // gain for feedforward inhibition
    this->ff0 = 0.1;          // threshold for feedforward inhibition
    this->fb = 0.5;           // gain for feedback inhibition
    this->fb_dt = 1 / 1.4;    // time step for fb inhibition (fb_tau=1.4)
    this->gi = 2;             // overall gain on inhibition
    this->avg_act_dt = 0.01;  // time step constant for updating acts_p_avg

    if(sizeof(dims) / sizeof(dims[0]) > 1) {
        this->N = dims[0] * dims[1];
        this->units = malloc(sizeof(unit) * this->N);
        for(i = 0; i < this->N; i++) {
            unit_ctor(&this->units[i]); // creating all units
        }
        // the unit array is 1D. The 2D structure of the
        // layer have no meaning in this part of the code
    } else {
        printf("dims argument should be of the type [rows,columns]\n");
    }

    this->acts_p_avg = layer_get_acts_avg(this);
    float *activities = alloca(this->N * sizeof(float));
    layer_activities(this, activities);
    //avg_act_n = MAX(sum(layer_activities > 0.4),1);
    int sum = 0;
    for(i = 0; i < this->N; i++)
        if(activities[i] > 0.4)
            sum++;
    if(sum < 1)
        sum = 1;
    float avg_act_n = sum;
    this->pct_act_scale = 1 / (avg_act_n + 2);
    this->netin_avg = 0;
    this->fbi = this->fb * layer_get_acts_avg(this);

    return this;
}

void layer_dtor(layer *this)
{
    free(this->units);
}

void layer_activities(layer *this, float *activities)
{
    int i;
    /* returns a vector with the activities of all units */
    for(i = 0; i < this->N; i++) {
        activities[i] = this->units[i].act;
    }
    layer_get_acts_avg(this);
}

void layer_scaled_acts(layer *this, float *scaled_acts)
{
    int i;
    /* returns a vector with the scaled activities of all units */
    for(i = 0; i < this->N; i++) {
        scaled_acts[i] = this->units[i].act * this->pct_act_scale;
    }
}

void
layer_cycle(layer *lay, int n_inps, float *raw_inputs, float *ext_inputs)
{
    int i, j;
    /* this function performs one Leabra cycle for the layer */
    /* raw_inputs = An Ix1 matrix, where I is the total number of inputs
     * from all layers. each input has already been scaled
     * by the pct_act_scale of its layer of origin and by
     * the wt_scale_rel factor.
     * ext_inputs = An Nx1 matrix denoting inputs that don't come
     * from another layer, where N is the number of
     * units in this layer. An empty matrix indicates
     * that there are no external inputs. */

    /* obtaining the net inputs */
    // netins = lay.wt*raw_inputs;
    //netins = lay->ce_wt * raw_inputs; // use contrast-enhanced weights?
    float *netins = calloc(lay->N, sizeof(float));
    for(i = 0; i < lay->N; i++) {
        for(j = 0; j < n_inps; j++) {
            netins[i] += lay->ce_wt[i][j] * raw_inputs[j];
        }
    }
    if(ext_inputs)
        for(i = 0; i < lay->N; i++)
            netins[i] = netins[i] + ext_inputs[i];

    /* inhibition */
    lay->netin_avg = 0;
    for(i = 0; i < lay->N; i++)
        lay->netin_avg += netins[i];
    lay->netin_avg /= lay->N;
    float ffi = lay->ff *
            (lay->netin_avg - lay->ff0) > 0 ?
                    lay->netin_avg - lay->ff0 :
                    0;
    lay->fbi = lay->fbi + lay->fb_dt * (lay->fb * layer_get_acts_avg(lay) - lay->fbi);
    float gc_i = lay->gi * (ffi + lay->fbi);

    // cycle method for all units
    int u;
    for(u = 0; u < lay->N; u++) {
        unit_cycle(&lay->units[u], netins[u], gc_i);
    }

    free(netins);
}

void layer_clamped_cycle(layer *this, float *input)
{
    int i;
    /* sets all unit activities equal to the input and updates all
     * the variables as in the cycle function.
     * input = vector specifying the activities of all units */
    for(i = 0; i < this->N; i++) {
        unit_clamped_cycle(&this->units[i], input[i]);
    }

    // updating inhibition for the next cycle
    this->fbi = this->fb * layer_get_acts_avg(this);
}

void layer_averages(layer *this, float *avg_s, float *avg_m, float *avg_l)
{
    int i;
    /* returns the s,m,l averages in the layer as vectors.
     * ss average is not returned, and avg_l is not
     * updated before being returned. */

    for(i = 0; i < this->N; i++) {
        avg_s[i] = this->units[i].avg_s;
        avg_m[i] = this->units[i].avg_m;
        avg_l[i] = this->units[i].avg_l;
    }
}

void layer_rel_avg_l(layer *this, float *l_avg_rel)
{
    int i;
    /* returns the relative values of avg_l. these are the dependent
     * variables rel_avg_l in all units used in latest XCAL */
    for(i = 0; i < this->N; i++)
        l_avg_rel[i] = unit_get_rel_avg_l(&this->units[i]);
}

void layer_updt_avg_l(layer *lay)
{
    int i;
    /* updates the long-term average (avg_l) of all the units in the
     * layer. usually done after a plus phase. */
    for(i = 0; i < lay->N; i++) {
        unit_updt_avg_l(&lay->units[i]);
    }
}

void layer_updt_long_avgs(layer *obj)
{
    /* updates the acts_p_avg and pct_act_scale variables.
     * these variables update at the end of plus phases instead of
     * cycle by cycle.
     * this version assumes full connectivity when updating
     * pct_act_scale. if partial connectivity were to be used, this
     * should have the calculation in WtScaleSpec::SLayActScale, in
     * leabraConSpec.cpp */
    obj->acts_p_avg =
            obj->acts_p_avg +
            obj->avg_act_dt *
            (layer_get_acts_avg(obj) - obj->acts_p_avg);

    float r_avg_act_n = round(obj->acts_p_avg * obj->N);
    if(r_avg_act_n < 1.0)
        r_avg_act_n = 1.0;

    obj->pct_act_scale = 1.0 / (r_avg_act_n + 2.0);
}

void layer_reset(layer *this)
{
    /* sets the activity of all units to random values,
     * and all other dynamic variables are also set accordingly.
     * used to begin trials from a random stationary point.
     * the activity values may also be set to zero (see unit.reset) */
    int u;
    for(u = 0; u < this->N; u++) {
        unit_reset(&this->units[u]);
    }
}

float layer_get_acts_avg(layer *this)
{
    int i;
    float avg_acts = 0;
    // get the value of acts_avg, the mean of unit activities

    for(i = 0; i < this->N; i++)
        avg_acts += this->units[i].act;
    avg_acts /= this->N;

    this->acts_avg = avg_acts;

    return avg_acts;
}
