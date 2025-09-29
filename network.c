#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <alloca.h>
#include <stdbool.h>
#include <stdint.h>

#include "misc.h"
#include "network.h"


network*
network_ctor(network *this,
		uint32_t n_lay, uint32_t dim_layers[][2],
		float **connections, float ****w0)
{
	uint32_t i, j;
	uint32_t row, col;
	/* costruttore della rete 'network'. */
	/* dim_layers = array 1-D. dim_layers[i] è un vettore [j][k], */
	/*              dove j è il numero di righe nel layer i, e k */
	/*              è il numero delle colonne nel layer i. */
	/* connections = array 2D. Se il layer j invia proiezioni al */
	/*               layer i, allora connections[i][j] = c > 0; 0 altrimenti */
	/* w0 = array di array. w0[i][j] è ma matrice dei pesi contenente i */
	/*      pesi iniziali per le connessioni fra il layer da j  a i */

	this->avg_l_lrn_max = 0.01;               /* massimo quantitativo di apprendimento "BCM" in XCAL */
	this->avg_l_lrn_min = 0.0;                /* minimo quantitativo di apprendimento "BCM" in XCAL */
	this->m_in_s = 0.1;                       /* proporzione fra avg di medio e breve termine in XCAL */
	this->m_lrn = 1;                          /* proporzione dell'apprendimento guidato da errore in XCAL */
	this->d_thr = 0.0001;                     /* soglia per la funzione di "check mark" in XCAL */
	this->d_rev = 0.1; network_get_m1(this);  /* valore inverso della funzione di "check mark" in XCAL */
	this->off = 1;                            /* 'offset' nella funzione SIG per incremento del constrasto */
	this->gain = 6;                           /* guadagno nella funzione SIG per incremento del constrasto */
	this->n_lays = n_lay;

	/* assegnazione delle matrici delle connessioni fra layer */
	CREATE_MATRIX2(float, tmp_connections, this->n_lays, this->n_lays);
	this->connections = tmp_connections;
	for(i = 0; i < n_lay; i++)
		memcpy(this->connections[i], connections[i], n_lay * sizeof(float));
	/** Normalizzazione delle righe di 'connections' di modo che la loro somma sia 1 */
	float row_sums[n_lay];
	for(row = 0; row < n_lay; row++) {
		row_sums[row] = 0;
		for(col = 0; col < n_lay; col++) {
			row_sums[row] += this->connections[row][col];
		}
	}
	for(row = 0; row < n_lay; row++) {
		if(row_sums[row] > 0) {
			for(col = 0; col < n_lay; col++) {
				this->connections[row][col] = this->connections[row][col] / row_sums[row];
			}
		}
	}

	/** Creazione dei layer */
	/* vettore che conterrà i layer */
	this->layers = calloc(this->n_lays, sizeof(layer)); /* cell array that will contain layers */
	this->n_units = 0;
	for(i = 0; i < n_lay; i++) {
		layer_ctor(&this->layers[i], dim_layers[i]);
		this->n_units = this->n_units + this->layers[i].N; /* conta il numero totale di unità nella rete */
	}

	/** Second test of argument dimensions */
	/* for(i = 0; i < n_lay; i++) { */
	/*   for(j = 0; j < n_lay; j++) { */
	/*     if(NULL == w0[i][j]) { */
	/* 	if(this->connections[i][j] > 0) { */
	/* 	  printf("Connected layers have no connection weights\n"); */
	/* 	} */
	/*     } else { */
	/* 	if(this->connections[i][j] == 0) { */
	/* 	  printf("Non-empty weight matrix for unconnected layers\n"); */
	/* 	} */
	/* 	uint32_t r, c; */
	/* 	//[r,c] = size(w0{i,j}); */
	/* 	r = malloc_usable_size(w0); */
	/* 	r = malloc_usable_size(**w0); */
	/* 	if(this->layers[i].N != r || this->layers[j].N != c) { */
	/* 	  //printf("Initial weigths are inconsistent with layer dimensions\n"); */
	/* 	} */
	/*     } */
	/*   } */
	/* } */

	/** Imopstazione dei pesi iniziali per ogni layer */
	/* prima si ricava quante unità proiettano verso il layer da tutta la rete */
	uint32_t *lay_inp_size = alloca(sizeof(int) * n_lay);
	memset(lay_inp_size, 0, sizeof(int) * n_lay);
	for(i = 0; i < n_lay; i++) {
		for(j= 0;j < n_lay; j++) {
			if(this->connections[i][j] > 0) {  /* se il layer j proietta verso il i */
				lay_inp_size[i] = lay_inp_size[i] + this->layers[j].N;
			}
		}
	}

	/* add the weights for each entry in w0 as a group of columns in wt */
	uint32_t ni, nj;
	uint32_t index;
	for(i = 0; i < n_lay; i++) {
		//net.layers{i}.wt = zeros(net.layers{i}.N,lay_inp_size(i));
		ni = this->layers[i].N;
		if(ni >0 && lay_inp_size[i] > 0) {
		    CREATE_MATRIX2(float, tmp_wt, ni, lay_inp_size[i]);
			this->layers[i].wt = tmp_wt;
			index = 0;
			for(j = 0; j < n_lay; j++) {
				if(this->connections[i][j] > 0) {  /* if layer j projects to layer i */
					nj = this->layers[j].N;
					//net.layers[i].wt(:,index:index+nj-1) = w0[i][j];
					for(row = 0; row < ni; row++) {
						memcpy(&this->layers[i].wt[row][index], w0[i][j][row], nj * sizeof(float));
						//for(col = index; col < index + nj; col++) printf("%d %d %f\n", row, col, this->layers[i].wt[row][col]);
					}
					index = index + nj;
				}
			}
		}
	}

	/* set the contrast-enhanced version of the weights */
	uint32_t lay;
	uint32_t nrow, ncol;
	for(lay = 0; lay < n_lay; lay++) {
		nrow = this->layers[lay].N;
		ncol = lay_inp_size[lay];
		if(row > 0 && ncol > 0) {
		    CREATE_MATRIX2(float, tmp_ce_wt, nrow, ncol);
			this->layers[lay].ce_wt = tmp_ce_wt;
			for(row = 0; row < nrow; row++) {
				for(col = 0; col < ncol; col++) {
					/*net.layers{lay}.ce_wt = bsxfun(@rdivide, 1, 1 + ...
	    (net.off*(1 - net.layers{lay}.wt)./net.layers{lay}.wt).^net.gain);*/
					this->layers[lay].ce_wt[row][col] = 1 /
							(1 + pow((this->off * ((1 - this->layers[lay].wt[row][col]) /
									this->layers[lay].wt[row][col] )),
									this->gain));
				}
			}
		}
	}

	/* set default learning rate */
	this->lrate = 0.1;

	return this;
} /* network_ctor */
void
network_dtor(network *this)
{
	uint32_t n_lay = 0;
	for(n_lay = 0; n_lay < this->n_lays; n_lay++) {
		if(this->layers[n_lay].wt) {
			free(this->layers[n_lay].wt);
			free(this->layers[n_lay].ce_wt);
		}
		layer_dtor(&this->layers[n_lay]);
	}
	free(this->layers);

	free(this->connections);

	unit_free_nxx1();
} /* network_dtor */

void
network_cycle(network *obj, float **inputs, float clamp_inp)
{
	uint32_t i;
	/* this function calls the cycle method for all layers.
     inputs = a cell array. inputs{i} is  a matrix that for layer i
     specifies the external input to each of its units.
     An empty matrix denotes no input to that layer.
     clamp_inp = a binary flag. 1 -> layers are clamped to their
     input value. 0 -> inputs summed to netins. */

	/** Testing the arguments and reshaping the input */
	//if(~iscell(inputs)) {
	//  error('First argument to cycle function should be an inputs cell');
	//}
	//if(length[inputs] != obj->n_lays) {
	//  error('Number of layers inconsistent with number of inputs in network cycle');
	//}
	//int inp;
	//for(inp = 0; inp < obj->n_lays; inp++) {  // reshaping inputs into column vectors
	//  if(NULL != inputs[inp]) {
	//    inputs{inp} = reshape(inputs{inp},obj.layers{inp}.N,1);
	//  }
	//}

	/** First we set all clamped layers to their input values */
	uint32_t *clamped_lays = calloc(obj->n_lays, sizeof(int));
	uint32_t lay;
	if(clamp_inp) {
		for(lay = 0; lay < obj->n_lays; lay++) {
			if(NULL != inputs[lay]) {
				layer_clamped_cycle(&obj->layers[lay], inputs[lay]);
				clamped_lays[lay] = 1;
			}
		}
	}

	/** We make a copy of the scaled activity for all layers */
	float **scaled_acts = calloc(obj->n_lays, sizeof(float*));
	for(lay = 0; lay < obj->n_lays; lay++) {
		scaled_acts[lay] = calloc(obj->layers[lay].N, sizeof(float));
		layer_scaled_acts(&obj->layers[lay], scaled_acts[lay]);
	}

	/** For each unclamped layer, we put all its scaled inputs in one
      column vector, and call its cycle function with that vector */
	uint32_t send, recv;
	for(recv = 0; recv < obj->n_lays; recv++) {
		if(!clamped_lays[recv]) { /* if the layer is not clamped */
			/* for each 'recv' layer we find its input vector */
			float *long_input = calloc(obj->n_units, sizeof(float)); /* preallocating for speed */
			uint32_t n_inps = 0;  /* will have the # of input units to 'recv' */
			uint32_t n_sends = 0; /* will have the # of layers sending to 'recv' */
			//wt_scale_rel = obj.connections(recv,logical(obj.connections(recv,:)));
			float *wt_scale_rel = alloca(obj->n_lays * sizeof(float));
			/* wt_scale_rel is the non-zero entires of row 'recv' */
			for(i = 0; i < obj->n_lays; i++) {
				wt_scale_rel[i] =
						obj->connections[recv][i] > 0 ?
								obj->connections[recv][i] :
								0;
			}
			for(send = 0; send < obj->n_lays; send++) {
				if(obj->connections[recv][send] > 0) {

					//long_input(1+n_inps:n_inps+obj.layers{send}.N) =
					//  wt_scale_rel(n_sends) * scaled_acts{send};
					for(i = n_inps; i < (n_inps + obj->layers[send].N); i++) {
						long_input[i] =
								wt_scale_rel[send] *
								scaled_acts[send][i-n_inps];
					}

					n_sends++;
					n_inps = n_inps + obj->layers[send].N;
				}
			}
			/* now we call 'cycle' */
			//obj.layers{recv}.cycle(long_input(1:n_inps),inputs{recv});
			layer_cycle(&obj->layers[recv], n_inps, long_input, inputs[recv]);

			free(long_input);
		}
	}

	for(lay = 0; lay < obj->n_lays; lay++) {
		free(scaled_acts[lay]);
	}
	free(scaled_acts);

	free(clamped_lays);
} /* network_cycle */

void
network_XCAL_learn(network *this)
{
	uint32_t i;
	uint32_t lay;
	/* XCAL_learn() applies the XCAL learning equations in order to
     modify the weights in the network. This is typically done at
     the end of a plus phase. The equations used come from:
     https://grey.colorado.edu/ccnlab/index.php/Leabra_Hog_Prob_Fix#Adaptive_Contrast_Impl
     Soft weight bounding and contrast enhancememnt are as in:
     https://grey.colorado.edu/emergent/index.php/Leabra */

	/** updating the long-term averages */
	for(lay = 0; lay < this->n_lays; lay++) {
		layer_updt_avg_l(&this->layers[lay]);
	}

	/** Extracting the averages for all layers */
	//avg_s = cell(1,this.n_lays);
	float **avg_s = calloc(this->n_lays, sizeof(float*));
	//avg_m = cell(1,this.n_lays);
	float **avg_m = calloc(this->n_lays, sizeof(float*));
	//avg_l = cell(1,this.n_lays);
	float **avg_l = calloc(this->n_lays, sizeof(float*));
	//avg_s_eff = cell(1,this.n_lays);
	float **avg_s_eff = calloc(this->n_lays, sizeof(float*));
	for(lay = 0; lay < this->n_lays; lay++) {
		avg_s[lay] = calloc(this->layers[lay].N, sizeof(float));
		avg_m[lay] = calloc(this->layers[lay].N, sizeof(float));
		avg_l[lay] = calloc(this->layers[lay].N, sizeof(float));
		avg_s_eff[lay] = calloc(this->layers[lay].N, sizeof(float));
		layer_averages(&this->layers[lay], avg_s[lay], avg_m[lay], avg_l[lay]);
		for(i = 0; i < this->layers[lay].N; i++) {
			avg_s_eff[lay][i] = this->m_in_s*avg_m[lay][i] + (1-this->m_in_s)*avg_s[lay][i];
		}
		/* at this point, the avg_X vectors are row vectors */
	}

	/** obtaining avg_l_lrn */
	//avg_l_lrn = cell(1,this.n_lays);
	float **avg_l_lrn = calloc(this->n_lays, sizeof(float*));
	for(lay = 0; lay < this->n_lays; lay++) {
		avg_l_lrn[lay] = calloc(this->layers[lay].N, sizeof(float));
		float *rel_avg_l = calloc(this->layers[lay].N, sizeof(float));
		layer_rel_avg_l(&this->layers[lay], rel_avg_l);
		for(i = 0; i < this->layers[lay].N; i++) {
			avg_l_lrn[lay][i] =
					this->avg_l_lrn_min +
					rel_avg_l[i] *
					(this->avg_l_lrn_max -
							this->avg_l_lrn_min);
		}
		free(rel_avg_l);
	}
	//assignin('base','avg_l_lrn',avg_l_lrn) /* if you wanna see */

	/** For each connection matrix, calculate the intermediate vars. */
	/* srs{i,j} = matrix of short-term averages
     where the rows correspond to the
     units of the receiving layer, columns
     to units of the sending layer. */
	CREATE_MATRIX2(float **, srs, this->n_lays, this->n_lays);
	/* ditto for avg_m */
	CREATE_MATRIX2(float **, srm, this->n_lays, this->n_lays);

	uint32_t rcv, snd;
	uint32_t r, s;
	for(rcv = 0; rcv < this->n_lays; rcv++) {
		for(snd = rcv; snd < this->n_lays; snd++) {
			/* notice we only calculate the 'upper triangle' of the
	 cell arrays because of symmetry */
			if(this->connections[rcv][snd] > 0 || this->connections[snd][rcv] > 0) {
			    CREATE_MATRIX2(float, tmp_srs, this->layers[rcv].N, this->layers[snd].N);
				srs[rcv][snd] = tmp_srs;
				CREATE_MATRIX2(float, tmp_srm, this->layers[rcv].N, this->layers[snd].N);
				srm[rcv][snd] = tmp_srm;

				for(r = 0; r < this->layers[rcv].N; r++) {
					for(s = 0; s < this->layers[snd].N; s++) {
						srs[rcv][snd][r][s] = avg_s_eff[rcv][r] * avg_s_eff[snd][s];
						srm[rcv][snd][r][s] = avg_m[rcv][r] * avg_m[snd][s];
					}
				}
				if(snd != rcv) { /* using symmetry) */
				    CREATE_MATRIX2(float, tmp_srs, this->layers[snd].N, this->layers[rcv].N);
					srs[snd][rcv] = tmp_srs;
					CREATE_MATRIX2(float, tmp_srm, this->layers[snd].N, this->layers[rcv].N);
					srm[snd][rcv] = tmp_srm;
					for(s = 0; s < this->layers[snd].N; s++) {
						for(r = 0; r < this->layers[rcv].N; r++) {
							srs[snd][rcv][s][r] = srs[rcv][snd][r][s];
							srm[snd][rcv][s][r] = srm[rcv][snd][r][s];
						}
					}

				}
			}
		}
	}

	/** calculate the weight changes */
	/* dwt{i,j} is the matrix of weight changes
     for the weights from layer j to i */
	CREATE_MATRIX2(float **, dwt, this->n_lays, this->n_lays);

	for(rcv = 0; rcv < this->n_lays; rcv++) {
		for(snd = 0; snd < this->n_lays; snd++) {
			if(this->connections[rcv][snd] > 0) {
				uint32_t sndN = this->layers[snd].N;
				CREATE_MATRIX2(float, tmp_dwt, this->layers[rcv].N, this->layers[snd].N);
				dwt[rcv][snd] = tmp_dwt;
				CREATE_MATRIX2(float, repmat, this->layers[rcv].N, sndN);
				for(r = 0; r < this->layers[rcv].N; r++) {
					for(s = 0; s < sndN; s++) {
						repmat[r][s] = avg_l[rcv][r];
					}
				}
				CREATE_MATRIX2(float, xcal1, this->layers[rcv].N, this->layers[snd].N);
				CREATE_MATRIX2(float, xcal2, this->layers[rcv].N, this->layers[snd].N);
				network_xcal(this, this->layers[rcv].N, this->layers[snd].N, srs[rcv][snd], srm[rcv][snd], xcal1);
				network_xcal(this, this->layers[rcv].N, this->layers[snd].N, srs[rcv][snd], repmat, xcal2);
				CREATE_MATRIX2(float, bsxfun_times, this->layers[rcv].N, this->layers[snd].N);
				for(r = 0; r < this->layers[rcv].N; r++) {
					for(s = 0; s < this->layers[snd].N; s++) {
						bsxfun_times[r][s] = avg_l_lrn[rcv][r] * xcal2[r][s];
					}
				}
				for(r = 0; r < this->layers[rcv].N; r++) {
					for(s = 0; s < this->layers[snd].N; s++) {
						dwt[rcv][snd][r][s] = this->lrate *
								this->m_lrn * xcal1[r][s] + bsxfun_times[r][s];
					}
				}
				/*-------------------*/
				FREE_MATRIX2(bsxfun_times);
				FREE_MATRIX2(xcal2);
				FREE_MATRIX2(xcal1);
				FREE_MATRIX2(repmat);
			}
		}
	}

	/** update weights (with weight bounding) */
	for(rcv = 0; rcv < this->n_lays; rcv++) {
		//DW = []; /* maybe I should preallocate... */
		uint32_t DW_rows = this->layers[rcv].N;
		uint32_t DW_cols = 0;
		for(snd = 0; snd < this->n_lays; snd++) {
			if(this->connections[rcv][snd] > 0) {
				DW_cols += this->layers[snd].N;
			}
		}
		if(DW_rows < 1 || DW_cols < 1) continue;
		CREATE_MATRIX2(float, DW, DW_rows, DW_cols);
		uint32_t snd_offset = 0;
		for(snd = 0; snd < this->n_lays; snd++) {
			if(this->connections[rcv][snd] > 0) {
				//DW[r] = [DW, dwt{rcv,snd}];
				for(r = 0; r < this->layers[rcv].N; r++) {
					memcpy(&DW[r][snd_offset],
							&dwt[rcv][snd][r][0],
							this->layers[snd].N*sizeof(float));
				}
				snd_offset += this->layers[snd].N;
			}
		}
		if(NULL != DW) {
			/* Here's the weight bounding part, as in the CCN book */
			for(r = 0; r < DW_rows; r++) {
				for(s = 0; s < DW_cols; s++) {
					if(this->layers[rcv].wt[r][s] > 0) {
						this->layers[rcv].wt[r][s] = this->layers[rcv].wt[r][s] +
								(1 - this->layers[rcv].wt[r][s]) * DW[r][s];
					} else {
						this->layers[rcv].wt[r][s] = this->layers[rcv].wt[r][s] +
								this->layers[rcv].wt[r][s] * DW[r][s];
					}
				}
			}
			/*disp(['mean weight change: ' num2str(sum(sum(abs(DW)))/numel(DW))]);*/
		}

		/*-------------------------*/
		FREE_MATRIX2(DW);
	}

	/** set the contrast-enhanced version of the weights */
	for(lay = 0; lay < this->n_lays; lay++) {
		uint32_t DW_rows = this->layers[lay].N;
		uint32_t DW_cols = 0;
		for(snd = 0; snd < this->n_lays; snd++) {
			if(this->connections[lay][snd] > 0) {
				DW_cols += this->layers[snd].N;
			}
		}
		if(DW_rows < 1 || DW_cols < 1) continue;
		for(r = 0; r < DW_rows; r++) {
			for(s = 0; s < DW_cols; s++) {
				//this.layers{lay}.ce_wt = bsxfun(@rdivide, 1, 1 +
				//		(this.off*(1 - this.layers{lay}.wt)./this.layers{lay}.wt).^this.gain);
				float tmp1 = 1 - this->layers[lay].wt[r][s];;
				float tmp2 = tmp1 / this->layers[lay].wt[r][s];
				float tmp3 = this->off * tmp2;
				float tmp4 = pow(tmp3, this->gain);
				float tmp5 = 1 + tmp4;
				float tmp6 = 1 / tmp5;
				this->layers[lay].ce_wt[r][s] = tmp6;
			}
		}
	}

	/*---------------------------------------------*/
	FREE_MATRIX2(dwt);
	FREE_MATRIX2(srm);
	FREE_MATRIX2(srs);

	for(i = 0; i < this->n_lays; i++) {
		free(avg_l_lrn[i]);
		free(avg_s_eff[i]);
		free(avg_l[i]);
		free(avg_m[i]);
		free(avg_s[i]);
	}
	free(avg_l_lrn);
	free(avg_s_eff);
	free(avg_l);
	free(avg_m);
	free(avg_s);
} /* network_XCAL_learn */

inline void
network_updt_long_avgs(network *this)
{ /* Aggiorna le variabili acts_p_avg e pct_act_scale di tutti i layer.
     Queste variabili vengono aggiornate al termine della fase positiva 
     invece che ciclo per cicle. I valori avg_l non vengono aggiornati qui.
     Questa versione da per assunto una connettività completa durante
     l'aggiornamento. Se si volesse usare una connettività parziale questa
     funzione dovrebbe avere la forma di WtScaleSpec::SLayActScale, in
     LeabraConSpec.cpp */
	uint32_t lay;
	for(lay = 0; lay < this->n_lays; lay++) {
		layer_updt_long_avgs(&this->layers[lay]);
	}
} /* network_updt_long_avgs */

inline float
network_get_m1(network *this)
{
	/* Ottiene il rapporto m1: la pendenza della parte sinistra della
     funzione di "check-mark" XCAL. Notare che include i segni negativi */
	float m = (this->d_rev - 1) / this->d_rev;
	this->m1 = m;

	return m;
} /* network_get_m1 */

void
network_xcal(network *this, uint32_t nr, uint32_t ns, float **x, float **th, float **xcal)
{
	uint32_t r, s;
	bool idx1, idx2;
	/* Questa funzione implementa la funzione di "check-mark" in XCAL.
     x = vettore di valori in ascissa. 
     th = vettore di valori di soglia, di dimensione uguale a quella di x */
	for(r = 0; r < nr; r++) {
		for(s = 0; s < ns; s++) {
			xcal[r][s] = 0;
			idx1 = (x[r][s] > this->d_thr) & (x[r][s] < (this->d_rev * th[r][s]));
			idx2 = x[r][s] >= this->d_rev*th[r][s];
			if(idx1)
				xcal[r][s] = network_get_m1(this) * x[r][s];
			if(idx2)
				xcal[r][s] = x[r][s] - th[r][s];
		}
	}
} /* network_xcal */

void
network_reset(network *this)
{
	/* Questa funzione assegna valori casuali all'attività di tutte le unità
     e tutte le variabili dinamiche vengono impostate di conseguenza.
     Da utilizzare all'inizio di un trial per partire da un punto di 
     partenza casuale. */
	int lay;
	for(lay = 0; lay < this->n_lays; lay++)
		layer_reset(&this->layers[lay]);
} /* network_reset */

void
network_set_weights(network *net, float **w)
{
}

void
network_get_weights(network *net)
{
}
