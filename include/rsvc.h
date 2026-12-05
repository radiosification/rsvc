/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef RSVC_H
#define RSVC_H

#include <stdbool.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

enum {
    RSVC_SAMPLE_RATE = 8000,
    RSVC2400_SAMPLES = 160,
    RSVC2400_BYTES = 6,
};

/* Caller-owned stream state. Initialize before each stream and keep it across
 * frames. The fields belong to the codec and may change between releases. */
typedef struct {
    uint32_t phase, start, end;
} rsvc_pitch_glide;

typedef struct {
    uint32_t epoch;
    int16_t real, imag;
} rsvc_harmonic_phase;

typedef struct {
    int32_t x1, x2, y1, y2;
} rsvc_highpass_section;

typedef struct {
    uint32_t power, minimum, blocks[6];
    uint8_t frame, head, count;
} rsvc_noise_floor;

typedef struct {
    int16_t speech[320];
    int32_t square[320],filtered[64],memx, memy;
    unsigned previous_bin;
    unsigned previous_voiced_period, pitch_tolerance_q16;
    unsigned unvoiced_pitch_halves;
    const int16_t *pitch_spectrum;
    unsigned fit_period;
    uint32_t fit_error[20];
    int32_t previous_gain;
    rsvc_highpass_section input_highpass[2];
    int16_t filtered_speech[320];
    int32_t windowed[320],input[512],re[257],im[257];
    uint32_t power[257];
    int32_t previous_endpoint[12];
    bool have_endpoint, previous_low_voice;
} rsvc_encoder;

typedef struct {
    uint32_t random, mixed_random, phase, wo, lsp[12],last_pcm_peak;
    uint32_t synthesis_epoch, noise_bin_epoch[256],noise_phase[256];
    rsvc_harmonic_phase periodic_phase[81];
    uint32_t envelope_key[12];
    int32_t envelope_re[129],envelope_im[129],envelope_power[257];
    int32_t envelope_gain, tilt_lpc[13],tilt_target;
    int32_t tilt_previous, tilt_input, tilt_noise_floor;
    bool envelope_valid, tilt_valid;
    int32_t previous_endpoint[12];
    rsvc_pitch_glide previous_glide;
    uint32_t last_low_voiced_wo;
    unsigned noise_grid_halves_left;
    int32_t energy, bg, overlap[160];
    int voiced;
    bool previous_half_voiced;
    rsvc_noise_floor noise_floor;
    int32_t envelope_even_power[128], envelope_remove;
} rsvc_decoder;

typedef rsvc_encoder rsvc2400_encoder;
typedef rsvc_decoder rsvc2400_decoder;

void rsvc2400_encoder_init(rsvc2400_encoder *state);
void rsvc2400_decoder_init(rsvc2400_decoder *state);
/* Older packets use a different voicing codebook. */
void rsvc2400_encode(rsvc2400_encoder *state, uint8_t *packet, const int16_t *pcm);
/* Returns true if either half of the frame is voiced. */
bool rsvc2400_decode(rsvc2400_decoder *state, int16_t *pcm, const uint8_t *packet);

#ifdef __cplusplus
}
#endif

#endif
