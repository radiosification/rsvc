/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "rsvc1200_npp.h"

#include <string.h>

enum {
    bands = RSVC1200_NPP_BANDS,
    pcm_q = 11,
    energy_pcm_q = 6,
    coeff_q = 28,
    rate_q = 16,
    gain_q = 24,
    unity = 1 << gain_q,
    frames_per_minimum = 8,
};

/* Second-order low-pass sections at 150, 300, 550, 900, 1400, 2100 and
 * 3000 Hz. Adjacent outputs are subtracted to form bands that sum to PCM. */
static const struct {
    int32_t b0, a1, a2;
} crossover[bands - 1] = {
    {858948, -492238862, 227239197},
    {3183022, -448073307, 192369941},
    {9512702, -376189570, 145804920},
    {22037504, -279764047, 99478606},
    {44958590, -149526870, 60925775},
    {84900016, 24706281, 46458325},
    {152749329, 253083375, 89478485},
};

static int64_t rounded_shift(int64_t value, unsigned bits)
{
    return (value + (INT64_C(1) << (bits - 1)) - (value < 0)) >> bits;
}

void rsvc1200_npp_init(rsvc1200_npp *state)
{
    memset(state, 0, sizeof *state);
    for (unsigned band = 0; band < bands; ++band)
        state->gain[band] = unity;
}

static void split_sample(int32_t memory[bands - 1][2], int16_t pcm, int32_t output[bands])
{
    const int32_t input = (int32_t)pcm * (1 << pcm_q);
    int32_t lower = 0;
    for (unsigned band = 0; band < bands - 1; ++band) {
        const int64_t weighted = (int64_t)crossover[band].b0 * input;
        const int32_t low = (int32_t)rounded_shift(weighted, coeff_q) + memory[band][0];
        memory[band][0] = (int32_t)rounded_shift(2 * weighted - (int64_t)crossover[band].a1 * low,
                                                 coeff_q) + memory[band][1];
        memory[band][1] = (int32_t)rounded_shift(weighted - (int64_t)crossover[band].a2 * low, coeff_q);
        output[band] = low - lower;
        lower = low;
    }
    output[bands - 1] = input - lower;
}

void rsvc1200_npp_process(rsvc1200_npp *state, int16_t pcm[RSVC1200_NPP_SAMPLES])
{
    const bool warmup = state->blocks == 0;
    int32_t replay[bands - 1][2];
    if (!warmup)
        memcpy(replay, state->filter_memory, sizeof replay);

    uint64_t energy[bands] = {0};
    for (unsigned i = 0; i < RSVC1200_NPP_SAMPLES; ++i) {
        int32_t signal[bands];
        split_sample(state->filter_memory, pcm[i], signal);
        for (unsigned band = 0; band < bands; ++band) {
            const int64_t sample = rounded_shift(signal[band], pcm_q - energy_pcm_q);
            energy[band] += (uint64_t)(sample * sample);
        }
    }

    int32_t targets[bands], rates[bands];
    for (unsigned band = 0; band < bands; ++band) {
        const uint64_t measured = energy[band] / RSVC1200_NPP_SAMPLES;
        const uint64_t previous = state->power[band];
        const uint64_t power = warmup && state->frames == 0 ? measured :
            (7 * previous + 3 * measured + 5) / 10;
        state->power[band] = power;
        if (state->frames == 0 || power < state->minimum[band])
            state->minimum[band] = power;
        uint64_t noise = state->minimum[band];
        for (unsigned i = 0; i < state->blocks; ++i)
            if (state->history[i][band] < noise)
                noise = state->history[i][band];

        /* Noise subtraction with a 6 dB floor, then fast opening and slow closing. */
        const uint64_t signal = measured > power ? measured : power;
        const uint64_t reduction = (75366 * noise) / ((1 << (2 * energy_pcm_q)) + signal);
        targets[band] = reduction >= (1 << (rate_q - 1)) ?
            unity / 2 : unity - (int32_t)(reduction << (gain_q - rate_q));
        rates[band] = targets[band] > state->gain[band] ? 7864 : 786;
    }

    if (++state->frames == frames_per_minimum) {
        memcpy(state->history[state->next_block], state->minimum, sizeof state->minimum);
        state->next_block = (state->next_block + 1) % RSVC1200_NPP_HISTORY;
        if (state->blocks < RSVC1200_NPP_HISTORY)
            ++state->blocks;
        state->frames = 0;
    }
    if (warmup)
        return;

    /* Replay this block to apply the gain without storing all band samples. */
    for (unsigned i = 0; i < RSVC1200_NPP_SAMPLES; ++i) {
        int32_t signal[bands];
        split_sample(replay, pcm[i], signal);
        int64_t removed = 0;
        for (unsigned band = 0; band < bands; ++band) {
            state->gain[band] += (int32_t)rounded_shift(
                (int64_t)rates[band] * (targets[band] - state->gain[band]), rate_q);
            removed += (int64_t)(unity - state->gain[band]) * signal[band];
        }
        const int64_t sample = rounded_shift((int64_t)pcm[i] * (INT64_C(1) << (gain_q + pcm_q)) - removed,
                                             gain_q + pcm_q);
        pcm[i] = sample > INT16_MAX ? INT16_MAX : sample < INT16_MIN ? INT16_MIN : (int16_t)sample;
    }
}
