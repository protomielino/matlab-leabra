#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <unistd.h>

#define STB_DS_IMPLEMENTATION
#include "stb_ds.h"

#include <raylib.h>
#define RAYMATH_IMPLEMENTATION
#include <raymath.h>

#include "maths.h"

#include "misc.h"
#include "network.h"
#include "linspace.h"
#include "randperm.h"

void patterns_simple(uint32_t *n_inputs, float ***patterns, uint32_t n_units[], uint32_t n_lays);
void patterns_random(uint32_t *n_inputs, float ***patterns, uint32_t n_units[], uint32_t n_lays);
void patterns_alphas(uint32_t *n_inputs, float ***patterns, uint32_t n_units[], uint32_t n_lays);
void net_plot(network *net, uint32_t dim_lays[][2], float **connections, float mean_errs[], uint32_t num_epochs, uint32_t num_trials, uint32_t cur_epoch, uint32_t cur_trial);

#undef PLOT
#undef FB
//#define FB
//#define PLOT

#define WIDTH  1360
#define HEIGHT 700

Vector2 mouse_screen;
Vector2 mouse_world;

Vector2 offset;
Vector2 scale;

Vector2 startPan;

int bx, tx, dx;
int by, ty, dy;
int textDim;
char text[1024] = {};

size_t frameCounter;

bool show_help;
bool show_HUD;

void showHUD()
{
    if(show_HUD) {
        sprintf(text, "counter: %ld", frameCounter);
        DrawText(text, 10, ty, textDim, WHITE);
        ty += dy;
        sprintf(text, "offset: {%d, %d} [CLICK+DRAG]", (int)offset.x, (int)offset.y);
        DrawText(text, 10, ty, textDim, WHITE);
        ty += dy;
        sprintf(text, "scale: {%.2f, %.2f} [WHEEL]", scale.x, scale.y);
        DrawText(text, 10, ty, textDim, WHITE);
        ty += dy;
        ty += dy;
    }
}

void showHelp()
{
    if(show_help) {
        sprintf(text, "[R]\t reset pan & zoom");
        DrawText(text, 10, ty, textDim, WHITE);
        ty += dy;
        sprintf(text, "[MMB] reset pan");
        DrawText(text, 10, ty, textDim, WHITE);
        ty += dy;
        ty += dy;
    }
}

void processInputs()
{
    if(IsKeyDown(KEY_R) && IsKeyDown(KEY_LEFT_SHIFT)) {
        offset = (Vector2){-WIDTH/2.0f, -HEIGHT/2.0f};
        offset = Vector2Divide(offset, scale);
        scale = Vector2One();
    }
    if (IsMouseButtonPressed(MOUSE_BUTTON_MIDDLE)) {
        offset = (Vector2){-WIDTH/2.0f, -HEIGHT/2.0f};
        offset = Vector2Divide(offset, scale);
    }
    if(IsKeyPressed(KEY_H) && IsKeyDown(KEY_LEFT_SHIFT)) {
        show_HUD = !show_HUD;
    }
    if(IsKeyPressed(KEY_H) && !IsKeyDown(KEY_LEFT_SHIFT)) {
        show_help = !show_help;
    }
}

void updatePanZoom()
{
    //----------------------------------------------------------------------------------
    // pan-zoom
    //----------------------------------------------------------------------------------
    // Just grab a copy of mouse coordinates for convenience
    mouse_screen = (Vector2){ (float)GetMouseX(), (float)GetMouseY() };
    mouse_world = ScreenToWorld(mouse_screen);

    // For panning, we need to capture the screen location when the user starts
    // to pan...
    if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
        startPan = mouse_screen;
    }

    // ...as the mouse moves, the screen location changes. Convert this screen
    // coordinate change into world coordinates to implement the pan. Simples.
    if (IsMouseButtonDown(MOUSE_BUTTON_LEFT)) {
        offset = Vector2Subtract(
                offset,
                Vector2Divide(
                        Vector2Subtract(mouse_screen, startPan),
                        scale));

        // Start "new" pan for next epoch
        startPan = mouse_screen;
    }

    // For zoom, we need to extract the location of the cursor before and after the
    // scale is changed. Here we get the cursor and translate into world space...
    Vector2 mouseWorld_BeforeZoom = {};
    mouseWorld_BeforeZoom = ScreenToWorld(mouse_screen);

    // ...change the scale as required...
    if (GetMouseWheelMove() > 0) {
        scale.x *= 1.1f;
        scale.y *= 1.1f;
    } else if (GetMouseWheelMove() < 0) {
        scale.x *= 0.9f;
        scale.y *= 0.9f;
    }

    // ...now get the location of the cursor in world space again - It will have changed
    // because the scale has changed, but we can offset our world now to fix the zoom
    // location in screen space, because we know how much it changed laterally between
    // the two spatial scales. Neat huh? ;-)
    Vector2 mouseWorld_AfterZoom = {};;
    mouseWorld_AfterZoom = ScreenToWorld(mouse_screen);
    offset = Vector2Add(
            offset,
            Vector2Subtract(
                    mouseWorld_BeforeZoom,
                    mouseWorld_AfterZoom));
}

void initPanZoom(Vector2 pan, Vector2 sca)
{
    startPan = pan;

    offset = (Vector2){-WIDTH/2.0f, -HEIGHT/2.0f};
    scale = sca;
}

void initHUD()
{
    textDim = 20;

    by = 50;
    ty = by;
    dy = textDim;
    bx = 10;
    tx = bx;
    dx = textDim;
}

Vector3 linePen;
bool linePenFirst;

int main(int argc, char *argv[])
{
    srand(clock());
    srand48(clock());
    frameCounter = 0;

    // Initialization

    linePen = Vector3Zero();
    linePenFirst = true;

    // Initialise offset so 0,0 top left of the screen
    initPanZoom(Vector2Zero(), Vector2One());
    initHUD();

    //---------------------------------------------------------------------------------------

    InitWindow(WIDTH, HEIGHT, "Particle Life");
    //SetWindowState(FLAG_FULLSCREEN_MODE);
    SetTargetFPS(30);
    //--------------------------------------------------------------------------------------

    uint32_t i, j;
    uint32_t pause = 1;

    /** 1) Primo, si specificano le dimensioni e le connettività dei layer */
    /* A questo punto i layer sono o completamente connessi o disconnessi */

    /* 1.1) Imposta le dimensioni dei layer */
    uint32_t dim_lays[][2] = {{5,5}, {5,5}, {5,5}};
#define num_layer ARRAY_SIZE(dim_lays) /* numero di layer */

    /* 1.2) Specifica le connettività fra i layer */
    /* connections[i][j] = c significa che il layer i riceve connessioni dal layer j
     e che queste hanno un peso relafivo pari a c. In questo caso le connessioni di
     feedback sono 5 volre più deboli. I pesi relativi scalati del layer i derivano
     da i valori della riga i maggiori di 0
     Il costruttore della rete normalizzerà i valori di questa matrice in modo che
     i valori di una riga maggiori di zero si sommeranno ad 1 */
    float connections_init[num_layer][num_layer] = {
            {0.00, 0.00, 0.00},
            {1.00, 0.00, 0.20},
            {0.00, 1.00, 0.00}
    };
    CREATE_MATRIX2(float, connections, num_layer , num_layer );
    for (i = 0; i < num_layer; i++)
        memcpy(connections[i], connections_init[i], num_layer * sizeof(float)); /* assegna layer connection matrix */

    /** 2) Ora specifichiamo la matrice dei pesi iniziali */
    uint32_t n_lays = num_layer;  /* numero di layer */

    uint32_t n_units[num_layer]; /* numero unità in ciascun layer */
    for(i = 0; i < n_lays; i++) {
        n_units[i] = dim_lays[i][0]*dim_lays[i][1];
    }
    /* questa matrice(di matrici) conterrà tutte le matrici delle connessioni iniziali */
    CREATE_MATRIX2(float**, w0, num_layer, num_layer);
    uint32_t rcv, snd;
    for(rcv = 0; rcv < n_lays; rcv++) {
        for(snd = 0; snd < n_lays; snd++) {
            if(connections[rcv][snd] > 0) {
                /* pesi inizializzati casualmente fra 0.3 and 0.7,
				   nei pressi di 0.5 a causa dell'incremento di contrasto */
                CREATE_MATRIX2(float, tmp_arr, n_units[rcv], n_units[snd]);
                w0[rcv][snd] = tmp_arr;
                uint32_t r, s;
                for(r = 0; r < n_units[rcv]; r++)
                    for(s = 0; s < n_units[snd]; s++)
                        w0[rcv][snd][r][s] = RNDF(0.25, 0.75);
                /* notare che le dimensioni del layer non contano; solo il numero
				   di unità ha importanza. I layer sono bidimensionali solo a scopo
				   di visualizzazione. */
            } else {
                w0[rcv][snd] = NULL;
            }
        }
    }

    /** 3) Crea la rete utilizzando il costruttore */
    network net;
    network_ctor(&net, n_lays, dim_lays, connections, w0);

    /** 4) Creiamo qualche imput */
    uint32_t n_inputs = 5;  /* number of input-output patterns to associate */
    CREATE_MATRIX2(float*, patterns, n_inputs, 2);
    patterns_simple(&n_inputs, patterns, n_units, n_lays); /* ricorda che questa modifica n_inputs a 5  */
    //patterns_random(&n_inputs, patterns, n_units, n_lays);
    //patterns_alphas(&n_inputs, patterns, n_units, n_lays);

    /** 5) Addestra la rete */

    /* Specifica i parametri di addestramento */
#define n_epochs 15        /* num epochs. each epoch all input patterns are presented. */
#define n_trials n_inputs  /* num trials. one input pattern per trial. */
#define n_minus  50        /* num minus cycles per trial.*/
#define n_plus   25        /* num plus cycles per trial.*/
    float lrate_sched[n_epochs];
    linspace(0.8, 0.2, n_epochs, lrate_sched); /* learning rate schedule */

    float errors[n_epochs][n_trials]; /* error (cos) per pattern */
    float mean_errs[n_epochs];
    for(i = 0; i < n_epochs; i++) {
        for(j = 0; j < n_trials; j++) {
            errors[i][j] = 0;
        }
        mean_errs[i] = 0;
    }

    uint32_t epoch = 0;
    uint32_t trial = 0;

    // Update
    //----------------------------------------------------------------------------------

    updatePanZoom();
    processInputs();

    frameCounter++;
    //----------------------------------------------------------------------------------

    // Draw
    //----------------------------------------------------------------------------------
    for(epoch = 0; epoch < n_epochs; epoch++) {
        //printf("--- epoca %d ---\n", epoch);
        float *order = calloc(n_trials, sizeof(float));
        randperm(n_trials, n_trials, &order);

//        for(i = 0; i < n_trials; i++) {
//            if(epoch % 2 == 0) {
//                order[i] = i + 1;
//            } else {
//                order[i] = n_trials - i;
//            }
//        }
//
        net.lrate = lrate_sched[epoch]; /* rateo di apprendimento per questa epoca */
        //net.lrate = epoch < 1 ? 0.8 : mean_errs[epoch-1]*2;

        BeginDrawing(); {
            ClearBackground(BLACK);

            for(trial = 0; trial < n_trials; trial++) {
                //printf("\ntrial %d\n", trial);
                network_reset(&net);  /* randomizza le attività di tutte le unità */
                uint32_t pat = order[trial] - 1;  /* ingressi da presentare in questa sessione di prove */

                /* ++++++ MINUS PHASE +++++++ */
                //printf("++++++ MINUS PHASE +++++++\n");
                float **inputs = calloc(n_lays, sizeof(float*));
                inputs[0] = patterns[pat][0];
                uint32_t minus;
                for(minus = 0; minus < n_minus; minus++) { /* ciclo minus: layer 0 è "clampato" */
                    network_cycle(&net, inputs, 1);
#ifdef PLOT
                    net_plot(&net, dim_lays, connections, mean_errs, n_epochs, n_trials, epoch, trial);
                    //	                    if(pause)
                    //	                        usleep(5000);
#endif
                }
                float *outs = calloc(net.layers[n_lays-1].N, sizeof(float));
                layer_activities(&net.layers[n_lays-1], outs); /* salvataggio degli output per i test */

                /* +++++++ PLUS PHASE +++++++ */
                //printf("+++++++ PLUS PHASE +++++++\n");
                inputs[0] = patterns[pat][0];
                inputs[n_lays-1] = patterns[pat][1];
                uint32_t plus;
                for(plus = 0; plus < n_plus; plus++) { /* ciclo plus: layer 0 e n_lays-1 sono "clampati" */
                    network_cycle(&net, inputs, 1);
#ifdef PLOT
                    net_plot(&net, dim_lays, connections, mean_errs, n_epochs, n_trials, epoch, trial);
                    //	                    if(pause)
                    //	                        usleep(5000);
#endif
                }

                network_updt_long_avgs(&net); /* aggiornamento medie utilizzate per la scalatura degli input della rete */

                /* +++++++ LEARNING +++++++ */
                //printf("++++++++ LEARNING ++++++++\n");
                network_XCAL_learn(&net); /* aggiorna le variabili avg_l e applica apprendimento XCAL */
#ifdef PLOT
                net_plot(&net, dim_lays, connections, mean_errs, n_epochs, n_trials, epoch, trial);
                //	                if(pause)
                //	                    usleep(5000);
#endif

                /* +++++++ ERRORS +++++++ */
                /* Qui viene usato solo il coseno dell'errore */
                //printf("\n");
                //printf("+++++++ ERRORS +++++++\n");
                float summ = 0;
                float norm_outs = 0;
                float norm_patterns = 0;
                for(i = 0; i < net.layers[n_lays-1].N; i++) {
                    summ += outs[i] * patterns[pat][1][i];
                    norm_outs += outs[i] * outs[i];
                    norm_patterns += patterns[pat][1][i] * patterns[pat][1][i];
                }
                norm_outs = sqrt(norm_outs);
                norm_patterns = sqrt(norm_patterns);

                errors[epoch][pat] = 1 - (summ / (norm_outs * norm_patterns));
                if(!isnormal(errors[epoch][pat]))
                    errors[epoch][pat] = 1;

                mean_errs[epoch] += errors[epoch][pat];

                /*---------------------------------*/
                free(outs);
                free(inputs);
            }

            mean_errs[epoch] /= n_trials;
            printf("--- epoca %2d || ", epoch);
            printf("errore medio = %f ||", mean_errs[epoch]);
            printf("\n");

            /*---------------------------------*/
            free(order);

            DrawFPS(20, 20);
            //----------------------------------------------------------------------------------
        } EndDrawing();
    }

    printf("\n");
    for(epoch = 0; epoch < n_epochs; epoch++) {
        for(trial = 0; trial < n_inputs; trial++) {
            printf("%f ", errors[epoch][trial]);
        }
        printf("\n");
    }
    printf("\n");
    for(epoch = 0; epoch < n_epochs; epoch++) {
        printf("errore medio = %f\n", mean_errs[epoch]);
    }

    /*---------------------------------------------------------*/
    for(i = 0; i < n_inputs; i++) {
        free(patterns[i][0]);
        free(patterns[i][1]);
    }
    free(patterns);

    network_dtor(&net);

    FREE_MATRIX2(w0);
    FREE_MATRIX2(connections);

    // De-Initialization
    //--------------------------------------------------------------------------------------
    CloseWindow();        // Close window and OpenGL context
    //--------------------------------------------------------------------------------------

    return 0;
}

void patterns_random(uint32_t *n_inputs, float ***patterns, uint32_t n_units[], uint32_t n_lays)
{
    uint32_t i, j;
    float prop = 0.3; /* the proportion of active units in the patterns */
    for(i = 0; i < *n_inputs; i++) {
        patterns[i][0] = calloc(n_units[0], sizeof(float));
        patterns[i][1] = calloc(n_units[n_lays-1], sizeof(float));
        for(j = 0; j < n_units[0]; j++) {
            patterns[i][0][j] = round(2*prop*RNDF(0, 1));  /* either 0 or 1 */
            /* either 0.01 or 0.96 */
            patterns[i][0][j] *=  0.95;
            patterns[i][0][j] +=  0.01;
        }
        for(j = 0; j < n_units[n_lays-1]; j++) {
            patterns[i][1][j] = round(2*prop*RNDF(0, 1)); /* either 0 or 1 */
            /* either 0.01 or 0.96 */
            patterns[i][1][j] *=  0.95;
            patterns[i][1][j] +=  0.01;
        }
    }
}

void
patterns_simple(uint32_t *n_inputs, float ***patterns, uint32_t n_units[], uint32_t n_lays)
{
    uint32_t p;
    uint32_t r, c;
    uint32_t off;

    *n_inputs = 5;  /* numero di coppie/pattern di inpot-output da associare */

    float pats_i[5][5][5] =
    {
            {
                    {0, 0, 1, 0, 0},
                    {0, 0, 1, 0, 0},
                    {0, 0, 1, 0, 0},
                    {0, 0, 1, 0, 0},
                    {0, 0, 1, 0, 0},
            }, {
                    {1, 1, 1, 1, 1},
                    {0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0},
            }, {
                    {1, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0},
                    {0, 0, 1, 0, 0},
                    {0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 1},
            }, {
                    {0, 0, 0, 0, 1},
                    {0, 0, 0, 1, 0},
                    {0, 0, 1, 0, 0},
                    {0, 1, 0, 0, 0},
                    {1, 0, 0, 0, 0},
            }, {
                    {1, 0, 0, 0, 1},
                    {0, 1, 0, 1, 0},
                    {0, 0, 1, 0, 0},
                    {0, 1, 0, 1, 0},
                    {1, 0, 0, 0, 1}
            }
    };

    float pats_o[5][5][5] =
    {
            {
                    {0, 0, 1, 0, 0},
                    {0, 0, 1, 0, 0},
                    {0, 0, 1, 0, 0},
                    {0, 0, 1, 0, 0},
                    {0, 0, 1, 0, 0},
            }, {
                    {1, 1, 1, 1, 1},
                    {0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0},
            }, {
                    {1, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0},
                    {0, 0, 1, 0, 0},
                    {0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 1},
            }, {
                    {0, 0, 0, 0, 1},
                    {0, 0, 0, 1, 0},
                    {0, 0, 1, 0, 0},
                    {0, 1, 0, 0, 0},
                    {1, 0, 0, 0, 0},
            }, {
                    {1, 0, 0, 0, 1},
                    {0, 1, 0, 1, 0},
                    {0, 0, 1, 0, 0},
                    {0, 1, 0, 1, 0},
                    {1, 0, 0, 0, 1}
            }
    };

    for(p = 0; p < 5; p++) {
        patterns[p][0] = calloc(n_units[0], sizeof(float));
        for(r = 0; r < 5; r++) {
            for(c = 0; c < 5; c++) {
                off = c + r * 5;
                patterns[p][0][off] = pats_i[p][r][c] * 0.98 + 0.01;
            }
        }
        patterns[p][1] = calloc(n_units[n_lays-1], sizeof(float));
        for(r = 0; r < 5; r++) {
            for(c = 0; c < 5; c++) {
                off = c + r * 5;
                patterns[p][1][off] = pats_o[p][r][c] * 0.98 + 0.01;
            }
        }
    }
}

void patterns_alphas(uint32_t *n_inputs, float ***patterns, uint32_t n_units[], uint32_t n_lays)
{
    uint32_t p;
    uint32_t r, c;
    uint32_t off;

    *n_inputs = 36;  /* numero di coppie/pattern di inpot-output da associare */

    float pats_i[36][8][8] =
    {
            {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* A (1) */
                    {0, 0, 0, 1, 1, 0, 0, 0},
                    {0, 0, 1, 0, 0, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* B (2) */
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* C (3) */
                    {0, 0, 0, 1, 1, 1, 0, 0},
                    {0, 0, 1, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 0, 1, 0, 0, 0, 1, 0},
                    {0, 0, 0, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* D (4) */
                    {0, 1, 1, 1, 1, 0, 0, 0},
                    {0, 1, 0, 0, 0, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 1, 0, 0},
                    {0, 1, 1, 1, 1, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* E (5) */
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* F (6) */
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* G (7) */
                    {0, 0, 0, 1, 1, 1, 0, 0},
                    {0, 0, 1, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0, 1, 1, 0},
                    {0, 0, 1, 0, 0, 0, 1, 0},
                    {0, 0, 0, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* H (8) */
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* I (9) */
                    {0, 0, 0, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* J (10) */
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 1, 0, 0},
                    {0, 0, 0, 0, 0, 1, 0, 0},
                    {0, 0, 0, 0, 0, 1, 0, 0},
                    {0, 0, 1, 0, 0, 1, 0, 0},
                    {0, 0, 0, 1, 1, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* K (11) */
                    {0, 1, 0, 0, 1, 0, 0, 0},
                    {0, 1, 0, 1, 0, 0, 0, 0},
                    {0, 1, 1, 0, 0, 0, 0, 0},
                    {0, 1, 0, 1, 0, 0, 0, 0},
                    {0, 1, 0, 0, 1, 0, 0, 0},
                    {0, 1, 0, 0, 0, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* L (12) */
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* M (13) */
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 1, 0, 0, 1, 1, 0},
                    {0, 1, 0, 1, 1, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* N (14) */
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 1, 0, 0, 0, 1, 0},
                    {0, 1, 0, 1, 0, 0, 1, 0},
                    {0, 1, 0, 0, 1, 0, 1, 0},
                    {0, 1, 0, 0, 0, 1, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* O (15) */
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* P (16) */
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* Q (17) */
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 1, 0, 1, 0},
                    {0, 1, 0, 0, 0, 1, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* R (18) */
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 1, 1, 0, 0, 0},
                    {0, 1, 0, 0, 0, 1, 1, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* S (19) */
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 0, 0, 0, 0},
                    {0, 0, 0, 0, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* T (20) */
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* U (21) */
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* V (22) */
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 0, 0, 1, 0, 0},
                    {0, 0, 1, 0, 0, 1, 0, 0},
                    {0, 0, 0, 1, 1, 0, 0, 0},
                    {0, 0, 0, 1, 1, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* W (23) */
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 1, 0, 1, 0},
                    {0, 1, 0, 1, 0, 1, 1, 0},
                    {0, 1, 1, 0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* X (24) */
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 0, 0, 1, 0, 0},
                    {0, 0, 0, 1, 1, 0, 0, 0},
                    {0, 0, 0, 1, 1, 0, 0, 0},
                    {0, 0, 1, 0, 0, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* Y (25) */
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 0, 1, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 1, 1, 1, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* Z (26) */
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 0, 0, 0, 0, 1, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 1, 0, 0, 0, 0},
                    {0, 0, 1, 0, 0, 0, 0, 0},
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* 0 (27) */
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 1, 1, 0, 0, 0, 1, 0},
                    {0, 1, 0, 1, 0, 0, 1, 0},
                    {0, 1, 0, 0, 1, 0, 1, 0},
                    {0, 1, 0, 0, 0, 1, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* 1 (28) */
                    {0, 0, 0, 1, 1, 0, 0, 0},
                    {0, 0, 1, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* 2 (29) */
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 0, 1, 0, 0},
                    {0, 0, 0, 1, 1, 0, 0, 0},
                    {0, 0, 1, 0, 0, 0, 0, 0},
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* 3 (30) */
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 0, 1, 0, 0},
                    {0, 0, 0, 0, 0, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* 4 (31) */
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 1, 1, 0, 0, 0},
                    {0, 0, 1, 0, 1, 0, 0, 0},
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* 5 (32) */
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* 6 (33) */
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 0, 0},
                    {0, 1, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* 7 (34) */
                    {0, 1, 1, 1, 1, 1, 1, 0},
                    {0, 0, 0, 0, 0, 0, 1, 0},
                    {0, 0, 0, 0, 0, 1, 0, 0},
                    {0, 0, 0, 0, 1, 0, 0, 0},
                    {0, 0, 0, 1, 0, 0, 0, 0},
                    {0, 0, 0, 1, 0, 0, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* 8 (35) */
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0},
            }, {
                    {0, 0, 0, 0, 0, 0, 0, 0},		/* 9 (36) */
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 1, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 1, 1, 1, 0},
                    {0, 0, 0, 0, 0, 0, 1, 0},
                    {0, 0, 1, 1, 1, 1, 0, 0},
                    {0, 0, 0, 0, 0, 0, 0, 0}
            }
    };

    float pats_o[36][1][38] =
    {
            /* A */ { {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* B */ { {0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* C */ { {0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* D */ { {0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* E */ { {0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* F */ { {0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* G */ { {0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* H */ { {0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* I */ { {0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* J */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* K */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* L */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* M */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* N */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* O */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* P */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* Q */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* R */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* S */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* T */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* U */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* V */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* W */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* X */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* Y */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* Z */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* 0 */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* 1 */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0}, },
            /* 2 */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0}, },
            /* 3 */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0}, },
            /* 4 */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0}, },
            /* 5 */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0}, },
            /* 6 */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0}, },
            /* 7 */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0}, },
            /* 8 */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0}, },
            /* 9 */ { {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1}  }
    };

    for(p = 0; p < 36; p++) {
        patterns[p][0] = calloc(n_units[0], sizeof(float));
        for(r = 0; r < 8; r++) {
            for(c = 0; c < 8; c++) {
                off = c + r * 8;
                patterns[p][0][off] = pats_i[p][r][c] * 0.98 + 0.01;
            }
        }
        patterns[p][1] = calloc(n_units[n_lays-1], sizeof(float));
        for(r = 0; r < 1; r++) {
            for(c = 0; c < 36; c++) {
                off = c + r * 36;
                patterns[p][1][off] = pats_o[p][r][c] * 0.98 + 0.01;
            }
        }
    }
}

void net_plot(
        network *net,
        uint32_t dim_lays[][2],
        float **connections,
        float mean_errs[],
        uint32_t num_epochs,
        uint32_t num_trials,
        uint32_t cur_epoch,
        uint32_t cur_trial)
{
    uint32_t lay = 0;

    uint32_t n_units_rows, n_units_cols;
    uint32_t unit_width, unit_height;
    uint32_t layer_gap_width, layer_gap_height;

    uint32_t r, c;
    uint32_t xini, yini;
    uint32_t xend, yend;

    n_units_rows = n_units_cols = 0;
    unit_width = unit_height = 3;
    layer_gap_width = layer_gap_height = 5;

    r = c = 0;
    xini = yini = 0;
    xend = yend = 0;

    // better than ClearBackground(BLACK);
    DrawRectangle(0, 0, WIDTH-1, HEIGHT-1, BLACK);

    for(lay = 0; lay < net->n_lays; lay++) {
        n_units_rows = dim_lays[lay][0];
        n_units_cols = dim_lays[lay][1];

        xini = xend + layer_gap_width;
        yini = 0 + layer_gap_height;

        xend = xini;
        yend = yini;

        for(c = 0; c < n_units_cols; c++) {
            xend += unit_width;
            yend = yini;

            for(r = 0; r < n_units_rows; r++) {
                yend += unit_height;

                //				uint32_t cc;
                //				cc = net->layers[lay].units[c + r * n_units_cols].act * 0x00FF;
                //				cc = cc | cc << 8 | cc << 16;
                DrawRectangle(xini, yini, xend-xini, yend-yini, /*cc*/WHITE);

                yini = yend;
            }

            xini = xend;
            yini = 0 + layer_gap_height;
        }
        DrawRectangleLines(xini, yini, xend-xini, yend-yini, WHITE);
    }

    float next_pos_x, next_pos_y;
    uint32_t epoch = 0;
    uint32_t maxX = WIDTH-1;
    uint32_t maxY = HEIGHT-1;

    if (linePenFirst) {
        linePen.x = 0.0f;
        linePen.y = -mean_errs[0] * maxY + maxY;;
        linePenFirst = false;
    }
    
    Color penColor = WHITE;
    for(epoch = 0; epoch < cur_epoch; epoch++) {
        next_pos_x = (float)epoch/(num_epochs-1);
        next_pos_x = maxX * next_pos_x;
        next_pos_y = -mean_errs[epoch] * maxY;
        next_pos_y = next_pos_y + maxY;
        DrawLine(linePen.x, linePen.y, next_pos_x, next_pos_y, penColor);

        //    if(epoch > 0 && epoch < num_epochs-1)
        //      line(next_pos_x, next_pos_y-15, next_pos_x, next_pos_y, 0x00FF00FF);

        linePen.x = next_pos_x;
        linePen.y = next_pos_y;
    }
    linePenFirst = true;
}
