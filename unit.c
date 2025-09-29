#include <stdlib.h>
#include <stdio.h>
#include <stdarg.h>
#include <ctype.h>
#include <string.h>
#include <stdbool.h>
#include <math.h>

#include "unit.h"

#include "linspace.h"

#define n_points 2000 // size of the precalculated vectors
static float *nxoxp1 = NULL;
static bool nxoxp1_not_empty;
static float *nxx1_dom = NULL;
static bool nxx1_dom_not_empty;

float interp1(const float *varargin_1, const float *varargin_2, int n, float varargin_3);

unit* unit_ctor(unit *u)
{
    // constant properties
    u->net_dt = 1/1.4;        // time step constant for update of 'net'
    u->integ_dt = 1;          // time step constant for integration of cycle dynamics
    u->vm_dt = 1/3.3;         // time step constant for membrane potential
    u->l_dn_dt = 1/2.5;       // time step constant for avg_l decrease
    u->adapt_dt = 1/144.;     // time step constant for adaptation
    u->ss_dt = 0.5;           // time step for super-short average
    u->s_dt = 0.5;            // time step for short average
    u->m_dt = 0.1;            // time step for medium-term average
    u->avg_l_dt = 0.1;        // time step for long-term average
    u->avg_l_max = 1.5;       // max value of avg_l
    u->avg_l_min = 0.1;       // min value of avg_l
    u->e_rev_e = 1;           // excitatory reversal potential
    u->e_rev_i = .25;         // inhibitory reversal potential
    u->e_rev_l = 0.3;         // leak reversal potential
    u->gc_l = 0.1;            // leak conductance
    u->thr = 0.5;             // normalized "rate threshold"
    u->spk_thr = 1.2;         // normalized spike threshold
    u->vm_r = 0.3;            // reset membrane potential after spike
    u->vm_gain = 0.04;        // gain that voltage produces on adaptation
    u->spike_gain = 0.00805;  // effect of spikes on adaptation
    u->l_up_inc = 0.2;        // increase in avg_l if avg_m has been 'large'

    // dynamic properties
    u->net = 0;
    u->v_m = 0.3;
    u->vm_eq = 0.3;
    u->adapt = 0;
    u->act = .2;
    u->spike = 0;
    u->avg_ss = u->act;
    u->avg_s = u->act;
    u->avg_m = u->act;
    u->avg_l = u->avg_l_min; unit_get_rel_avg_l(u);

    nxoxp1_not_empty = false;
    nxx1_dom_not_empty = false;

    return u;
}

inline void unit_cycle(unit *u, float net_raw, float gc_i)
{
    /* one Leabra cycle. called by the layer cycle method.
     *      net_raw = instantaneous, scaled, received input
     *      gc_i = fffb inhibition */

    // updating net input
    u->net = u->net + u->integ_dt * u->net_dt * (net_raw - u->net);

    // Finding membrane potential
    float I_net = u->net*(u->e_rev_e - u->v_m) + u->gc_l*(u->e_rev_l - u->v_m) +
            gc_i*(u->e_rev_i - u->v_m);
    // almost half-step method for updating v_m (adapt doesn't half step)
    float v_m_h = u->v_m + 0.5*u->integ_dt*u->vm_dt*(I_net - u->adapt);
    float I_net_h = u->net*(u->e_rev_e - v_m_h) + u->gc_l*(u->e_rev_l - v_m_h) +
            gc_i*(u->e_rev_i - v_m_h);
    u->v_m = u->v_m + u->integ_dt*u->vm_dt*(I_net_h - u->adapt);
    u->vm_eq = u->vm_eq + u->integ_dt*u->vm_dt*(I_net_h - u->adapt);

    /* Finding activation */
    // finding threshold excitatory conductance
    float g_e_thr = (gc_i*(u->e_rev_i-u->thr) + u->gc_l*(u->e_rev_l-u->thr) -
            u->adapt) / (u->thr - u->e_rev_e);
    // finding whether there's an action potential
    if(u->v_m > u->spk_thr) {
        u->spike = 1;
        u->v_m = u->vm_r;
    } else {
        u->spike = 0;
    }
    // finding instantaneous rate due to input
    float new_act;
    if(u->vm_eq <= u->thr) {
        new_act = unit_nxx1(u->vm_eq - u->thr);
    } else {
        new_act = unit_nxx1(u->net - g_e_thr);
    }
    // update activity
    u->act = u->act + u->integ_dt * u->vm_dt * (new_act - u->act);

    // update adaptation
    u->adapt = u->adapt + u->integ_dt*(u->adapt_dt*(u->vm_gain*(u->v_m - u->e_rev_l) -
            u->adapt) + u->spike*u->spike_gain);

    // update averages
    u->avg_ss = u->avg_ss + u->integ_dt * u->ss_dt * (u->act - u->avg_ss);
    u->avg_s = u->avg_s + u->integ_dt * u->s_dt * (u->avg_ss - u->avg_s);
    u->avg_m = u->avg_m + u->integ_dt * u->m_dt * (u->avg_s - u->avg_m);

}

inline void unit_clamped_cycle(unit *u, float input)
{
    /* This function performs one cycle of the unit when its activty
     * is clamped to an input value. The activity is set to be equal
     * to the input, and all the averages are updated accordingly. */

    // clamp the activty to the input
    u->act = input;

    // update averages
    u->avg_ss = u->avg_ss + u->integ_dt * u->ss_dt * (u->act - u->avg_ss);
    u->avg_s = u->avg_s + u->integ_dt * u->s_dt * (u->avg_ss - u->avg_s);
    u->avg_m = u->avg_m + u->integ_dt * u->m_dt * (u->avg_s - u->avg_m);
}

void unit_updt_avg_l(unit *u)
{
    /* This fuction updates the long-term average 'avg_l'
         u = this unit
         Based on the description in:
         https://grey.colorado.edu/ccnlab/index.php/Leabra_Hog_Prob_Fix#Adaptive_Contrast_Impl */

    if(u->avg_m > 0.2) {
        u->avg_l = u->avg_l + u->avg_l_dt*(u->avg_l_max - u->avg_m);
    } else {
        u->avg_l = u->avg_l + u->avg_l_dt*(u->avg_l_min - u->avg_m);
    }
    unit_get_rel_avg_l(u);
}

inline float unit_get_rel_avg_l(unit *u)
{
    // obtain the value of rel_avg_l
    float l_avg_rel = (u->avg_l - u->avg_l_min)/(u->avg_l_max - u->avg_l_min);
    u->rel_avg_l = l_avg_rel;
    return l_avg_rel;
}

inline void unit_reset(unit *this)
{
    /* This function sets the activity to a random value, and sets
     * all activity time averages equal to that value.
     * Used to begin trials from a random stationary point.
     * u.act = 0.05 + 0.9*rand; */
    this->act = 0;  // Randy begins trials with act=0
    this->avg_ss = this->act;
    this->avg_s = this->act;
    this->avg_m = this->act;
    this->avg_l = this->act; unit_get_rel_avg_l(this);
    this->net = 0;
    this->v_m = 0.3;
    this->vm_eq = 0.3;
    this->adapt = 0;
    this->spike = 0;
}

float unit_nxx1(float points)
{
    int i, j;
    int p;
    /*
     * f = nxx1(points) calculates the noisy x/(x+1) function for
     *  all values in the vector 'points'. The returned values come
     *  from the convolution of x/(x+1) with a Gaussian function.
     *  To avoid calculating the convolution every time, the first
     *  time the function is called a vector 'nxoxp1' is created,
     *  corresponding to the values of nxx1 at all the points in the
     *  vector 'nxx1_dom'. Once these vectors are in the workspace,
     *  subsequent calls to nxx1 use interpolation with these
     *  vectors in order to calculate their return values.
     * input - float points
     * output - Type  : float
     */

    if(NULL == nxoxp1 || NULL == nxx1_dom) {
        // we don't have precalculated vectors for interpolation
        float gain = 100; // gain of the xx1 function
        float mid = 2; // mid length of the domain
        float *domain = malloc(n_points * sizeof(float));
        linspace(-mid, mid, n_points, domain); // will be 'nxx1_dom'
        float *dom_g = malloc(2*n_points * sizeof(float));
        linspace(-2.0*mid, 2.0*mid, 2.0*n_points, dom_g); // domain of Gaussian
        float *values = calloc(n_points, sizeof(float)); // will be 'nxoxp1'
        float sd = .005; // standard deviation of the Gaussian
        float *gaussian = malloc(2*n_points * sizeof(float));
        for(i = 0; i < 2*n_points; i++) {
            gaussian[i] = exp(-(dom_g[i]*dom_g[i]) / (2.0*(sd*sd))) / (sd*sqrt(2.0*M_PI));
        }
        float *xx1 = malloc(n_points * sizeof(float));
        for(i = 0; i < n_points; i++) {
            float gd = gain*domain[i];
            if(gd > 0)
                xx1[i] = gd / (gd+1);
            else
                xx1[i] = 0;;
        }

        float low, high;
        for(p = 0; p < n_points; p++) {
            low = n_points - p + 1.0;
            high = 2.0*n_points - p;
            for(i = 0, j = low; j < high; i++, j++) {
                values[p] += xx1[i] * gaussian[j];
            }
            float sum = 0;
            for(j = low; j < high; j++) {
                sum += gaussian[j];
            }
            values[p] = values[p] / sum;
        }
        nxx1_dom = malloc(n_points * sizeof(float));
        memcpy(nxx1_dom, domain, n_points * sizeof(float));
        nxoxp1 = malloc(n_points * sizeof(float));
        memcpy(nxoxp1, values, n_points * sizeof(float));

        /*-------------------------------*/
        free(xx1);
        free(gaussian);
        free(values);
        free(dom_g);
        free(domain);
    }

    return interp1(nxx1_dom, nxoxp1, n_points, points);
}

void unit_free_nxx1()
{
    free(nxx1_dom);
    free(nxoxp1);
}

float interp1(
        const float *varargin_1,
        const float *varargin_2,
        int n, float varargin_3)
{
    float Vq;
    float y[n];
    float x[n];
    int low_i;
    int exitg1;
    float xtmp;
    int low_ip1;
    int high_i;
    int mid_i;
    int b_varargin_3;
    memcpy(&y[0], &varargin_2[0], n * sizeof(float));
    memcpy(&x[0], &varargin_1[0], n * sizeof(float));
    Vq = 0.0;
    low_i = 1;
    do {
        exitg1 = 0;
        if (low_i < n+1) {
            low_i++;
        } else {
            if (varargin_1[1] < varargin_1[0]) {
                for (low_i = 0; low_i < n/2; low_i++) {
                    xtmp = x[low_i];
                    x[low_i] = x[n-1 - low_i];
                    x[n-1 - low_i] = xtmp;
                    xtmp = y[low_i];
                    y[low_i] = y[n-1 - low_i];
                    y[n-1 - low_i] = xtmp;
                }
            }

            if (varargin_3 > x[n-1]) {
                Vq = y[n-1];
            } else if (varargin_3 < x[0]) {
                Vq = y[0];
            } else {
                low_i = 1;
                low_ip1 = 2;
                high_i = n;
                while (high_i > low_ip1) {
                    mid_i = (low_i + high_i) >> 1;
                    if (varargin_3 >= x[mid_i - 1]) {
                        low_i = mid_i;
                        low_ip1 = mid_i + 1;
                    } else {
                        high_i = mid_i;
                    }
                }

                if (varargin_3 >= (x[low_i] + x[low_i - 1]) / 2.0) {
                    b_varargin_3 = low_i;
                } else {
                    b_varargin_3 = low_i - 1;
                }

                Vq = y[b_varargin_3];
            }

            exitg1 = 1;
        }
    } while (exitg1 == 0);

    return Vq;
}
