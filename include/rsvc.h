/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef RSVC_H
#define RSVC_H

#include <stdbool.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

enum {
    RSVC_SAMPLE_RATE = 8000,
    RSVC3200_SAMPLES = 160,
    RSVC3200_BYTES = 8,
    RSVC2400_SAMPLES = 160,
    RSVC2400_BYTES = 6,
    RSVC1200_SAMPLES = 640,
    RSVC1200_BYTES = 12,
    RSVC600_SAMPLES = 1280,
    RSVC600_BYTES = 12,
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
#if !defined(RSVC_RATE) || RSVC_RATE == 600
    /* Rate K needs the input position to align pitch with its envelope. */
    int64_t pitch_samples_seen;
#endif
    /* One hop of squared input and the 47 preceding decimator samples. */
    int32_t square[127],filtered[64],memx, memy;
    unsigned previous_bin;
    unsigned previous_voiced_period, pitch_tolerance_q16;
    unsigned unvoiced_pitch_halves;
    const int16_t *pitch_spectrum;
    unsigned fit_period;
    uint32_t fit_error[20];
    int32_t input[512],re[257],im[257];
    uint32_t power[257];
} rsvc_pitch_state;

typedef struct {
    rsvc_pitch_state pitch;
    int32_t previous_gain;
    rsvc_highpass_section input_highpass[2];
    int16_t filtered_speech[320];
    int32_t windowed[320];
    int32_t previous_endpoint[12];
    bool have_endpoint, previous_low_voice;
} rsvc_encoder;

typedef struct {
    uint32_t random, mixed_random, phase, wo, lsp[12],last_pcm_peak;
    uint32_t synthesis_epoch, noise_bin_epoch[256],noise_phase[256];
    rsvc_harmonic_phase periodic_phase[81];
    uint32_t envelope_key[12];
    int32_t envelope_re[129],envelope_im[129],envelope_power[257];
    int32_t envelope_gain;
    bool envelope_valid;
    int32_t previous_endpoint[12];
    rsvc_pitch_glide previous_glide;
    uint32_t last_low_voiced_wo;
    unsigned noise_grid_halves_left;
    int32_t energy, bg, overlap[160];
    int voiced;
    bool previous_half_voiced;
#if !defined(RSVC_RATE) || RSVC_RATE == 2400
    bool diffuse_noise;
#endif
    rsvc_noise_floor noise_floor;
#if !defined(RSVC_RATE)
    bool mode3200;
#endif
    int32_t envelope_even_power[128], envelope_remove;
} rsvc_decoder;

/* When using a single-rate build, compile callers with the same RSVC_RATE
 * value. Use the same codebook revision at both ends of a stream. */
#if !defined(RSVC_RATE) || RSVC_RATE == 3200
typedef rsvc_encoder rsvc3200_encoder;
typedef rsvc_decoder rsvc3200_decoder;

void rsvc3200_encoder_init(rsvc3200_encoder *state);
void rsvc3200_decoder_init(rsvc3200_decoder *state);
/* The Gray-coded midpoint field jointly corrects gain and spectrum.
 * Fully unvoiced packets use the pitch field for midpoint gain and a
 * within-frame noise envelope. Other packets carry a 7-bit absolute pitch.
 * Use matching 3200 bit/s encoder and decoder versions. */
void rsvc3200_encode(rsvc3200_encoder *state, uint8_t *packet, const int16_t *pcm);
/* Returns true if either half of the frame is voiced. */
bool rsvc3200_decode(rsvc3200_decoder *state, int16_t *pcm, const uint8_t *packet);
#endif

#if !defined(RSVC_RATE) || RSVC_RATE == 2400
typedef rsvc_encoder rsvc2400_encoder;
typedef rsvc_decoder rsvc2400_decoder;

void rsvc2400_encoder_init(rsvc2400_encoder *state);
void rsvc2400_decoder_init(rsvc2400_decoder *state);
/* Fully unvoiced packets use the pitch field for midpoint gain,
 * a noise envelope and a wider phase step during frication.
 * Use matching 2400 bit/s encoder and decoder versions. */
void rsvc2400_encode(rsvc2400_encoder *state, uint8_t *packet, const int16_t *pcm);
/* Returns true if either half of the frame is voiced. */
bool rsvc2400_decode(rsvc2400_decoder *state, int16_t *pcm, const uint8_t *packet);
#endif

#if !defined(RSVC_RATE) || RSVC_RATE == 1200
typedef rsvc_encoder rsvc1200_encoder;
typedef rsvc_decoder rsvc1200_decoder;

void rsvc1200_encoder_init(rsvc1200_encoder *state);
void rsvc1200_decoder_init(rsvc1200_decoder *state);
void rsvc1200_encode(rsvc1200_encoder *state, uint8_t *packet, const int16_t *pcm);
void rsvc1200_decode(rsvc1200_decoder *state, int16_t *pcm, const uint8_t *packet);
#endif

#if !defined(RSVC_RATE) || RSVC_RATE == 600
/* Joint 600 codes 160 ms in 12 bytes.
 * Init returns true on success. Destroy each stream context after use. */
typedef struct { struct rsvc600_encode_context *context; } rsvc600_encoder;
typedef struct { struct rsvc600_decode_context *context; } rsvc600_decoder;

bool rsvc600_encoder_init(rsvc600_encoder *state);
bool rsvc600_decoder_init(rsvc600_decoder *state);
void rsvc600_encoder_destroy(rsvc600_encoder *state);
void rsvc600_decoder_destroy(rsvc600_decoder *state);
void rsvc600_encode(rsvc600_encoder *state, uint8_t *packet, const int16_t *pcm);
/* Returns false on a malformed packet. */
bool rsvc600_decode(rsvc600_decoder *state, int16_t *pcm, const uint8_t *packet);
#endif

#ifdef __cplusplus
}
#endif

#endif
