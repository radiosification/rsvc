/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "codec_kernels.h"

enum {
    frames_per_packet = 4,
    packet_samples = frames_per_packet * frame_samples,
    packet_bytes = 12,
    pitch_bits = 6,
    pitch_delta_bits = 3,
    gain_bits = 5,
    gain_vector_bits = 9,
    lpc_stage_bits = 7,
    lpc_updates = 2,
    lpc_entries = 3 << lpc_stage_bits,
    bend_stage_bits = 8,
    bend_entries = 1 << bend_stage_bits,
    packet_envelope_bits = lpc_updates * (3 * lpc_stage_bits + 1) + 2 * bend_stage_bits,
};

_Static_assert(frames_per_packet + 2 * (pitch_bits + pitch_delta_bits) +
               gain_bits + gain_vector_bits + packet_envelope_bits ==
               8 * packet_bytes, "RSVC 1200 80 ms packet layout");

#include "pitch_grid.h"

#include <books_bend.h>
static const unsigned lpc_widths[] = {lpc_stage_bits, lpc_stage_bits, lpc_stage_bits};
#include <gain_v10.h>
#define gain_vectors v10_gain_shapes
#define pitch_ratios v8_pitch_ratios

enum { gain_shape_frames = sizeof gain_vectors[0] / sizeof gain_vectors[0][0] };

static const unsigned *stage_widths(bool endpoint)
{
    (void)endpoint;
    return lpc_widths;
}

static unsigned stage_count(bool endpoint)
{
    (void)endpoint;
    return sizeof lpc_widths / sizeof lpc_widths[0];
}

typedef struct {
    unsigned indices[4];
    unsigned extra;
    bool predictive;
    lpc_spectral_vector envelope;
} lpc_update;

typedef struct {
    lpc_spectral_vector envelope;
    uint32_t pitch;
    unsigned gain;
    bool voiced;
} synthesis_frame;

static unsigned reference_index(uint32_t pitch)
{
    for (unsigned i = 0; i + 1 < (1u << pitch_bits); ++i)
        if (2u * pitch <= reference_pitches[i] + reference_pitches[i + 1])
            return i;
    return (1u << pitch_bits) - 1;
}

static uint32_t delta_pitch(uint32_t reference, unsigned index)
{
    const uint32_t pitch = (uint32_t)(((uint64_t)reference * pitch_ratios[index] + 16384) >> 15);
    const uint32_t maximum = noise_grid_wo + pitch_span;
    return pitch < noise_grid_wo ? noise_grid_wo : pitch > maximum ? maximum : pitch;
}

static void pack_pitch(uint8_t *packet, unsigned *at, const frame_analysis frames[2])
{
    if (!frames[0].voiced && !frames[1].voiced)
        return;
    const unsigned index = reference_index(frames[frames[1].voiced].pitch_wo);
    rsvc_pack(packet, at, index, pitch_bits);
    if (frames[0].voiced && frames[1].voiced) {
        unsigned best = 0;
        uint32_t error = UINT32_MAX;
        for (unsigned j = 0; j < (1u << pitch_delta_bits); ++j) {
            const uint32_t value = delta_pitch(reference_pitches[index], j);
            const uint32_t goal = frames[0].pitch_wo;
            const uint32_t distance = goal > value ? goal - value : value - goal;
            if (distance < error) {
                error = distance;
                best = j;
            }
        }
        rsvc_pack(packet, at, best, pitch_delta_bits);
    }
}

static void unpack_pitch(const uint8_t *packet, unsigned *at, synthesis_frame frames[2])
{
    frames[0].pitch = frames[1].pitch = noise_grid_wo;
    if (!frames[0].voiced && !frames[1].voiced)
        return;
    const uint32_t pitch = reference_pitches[rsvc_unpack(packet, at, pitch_bits)];
    frames[frames[1].voiced].pitch = pitch;
    if (frames[0].voiced && frames[1].voiced)
        frames[0].pitch = delta_pitch(pitch, (unsigned)rsvc_unpack(packet, at, pitch_delta_bits));
}

static unsigned clamp_gain(int gain)
{
    return gain < 0 ? 0 : gain > 31 ? 31 : (unsigned)gain;
}

static unsigned gain_reference(const frame_analysis frames[frames_per_packet])
{
    unsigned reference = frames[frames_per_packet - 1].gain;
    for (unsigned i = 0; i < frames_per_packet - 1; ++i)
        if (frames[i].gain > reference)
            reference = frames[i].gain;
    return reference;
}

static unsigned gain_vector(const frame_analysis frames[frames_per_packet], int reference)
{
    unsigned targets[gain_shape_frames], weights[gain_shape_frames];
    for (unsigned i = 0; i < gain_shape_frames; ++i) {
        targets[i] = frames[i].gain;
        weights[i] = i && frames[i].gain > frames[i - 1].gain + 4 ? 2 : 1;
    }
    unsigned best = 0, best_error = UINT_MAX;
    for (unsigned k = 0; k < (1u << gain_vector_bits); ++k) {
        unsigned error = 0;
        for (unsigned i = 0; i < gain_shape_frames; ++i) {
            const int delta = (int)clamp_gain(reference + gain_vectors[k][i]) - (int)targets[i];
            error += (unsigned)(delta * delta) * weights[i];
        }
        if (error < best_error) {
            best_error = error;
            best = k;
        }
    }
    return best;
}

static unsigned spare_pitch_bits(bool first, bool second)
{
    return first && second ? 0 : first || second ? pitch_delta_bits : pitch_bits + pitch_delta_bits;
}

static void spectral_bonuses(const bool voiced[frames_per_packet], unsigned bonus[lpc_updates])
{
    bonus[0] = spare_pitch_bits(voiced[0], voiced[1]);
    bonus[1] = spare_pitch_bits(voiced[2], voiced[3]);
}

static const int16_t (*base_book(bool endpoint, bool voiced, bool predictive))[spectral_order]
{
    return bend_endpoint_books[endpoint][voiced][predictive];
}

static const int16_t (*bonus_book(bool endpoint, bool voiced, bool predictive,
                                unsigned bits))[spectral_order]
{
    if (bits == pitch_delta_bits)
        return bend_endpoint_extra_3[endpoint][voiced][predictive];
    return bend_endpoint_extra_9[endpoint][predictive];
}

static void refine_lpc(const frame_analysis *frame, lpc_update *update, bool endpoint,
                       unsigned bonus)
{
    lpc12_bound(update->envelope);
    lpc_spectral_vector residual;
    for (unsigned j = 0; j < spectral_order; ++j)
        residual[j] = frame->envelope[j] - update->envelope[j];
    if (bonus) {
        const int16_t (*book)[spectral_order] = bonus_book(endpoint, frame->voiced, update->predictive, bonus);
        update->extra = lpc12_search_weighted(residual, book, 1u << bonus, frame->weights);
        for (unsigned j = 0; j < spectral_order; ++j)
            update->envelope[j] += book[update->extra][j];
        lpc12_bound(update->envelope);
    }
}

enum { lpc_beam_size = 5 };

static void first_stage_candidates(unsigned indices[lpc_beam_size], const lpc_spectral_vector target,
                                   const int16_t (*book)[spectral_order], unsigned entries)
{
    uint64_t scores[lpc_beam_size];
    for (unsigned i = 0; i < lpc_beam_size; ++i)
        scores[i] = UINT64_MAX;
    for (unsigned i = 0; i < entries; ++i) {
        uint64_t score = 0;
        for (unsigned j = 0; j < spectral_order; ++j) {
            const int64_t delta = target[j] - book[i][j];
            score += (uint64_t)(delta * delta);
        }
        if (score >= scores[lpc_beam_size - 1])
            continue;
        unsigned at = lpc_beam_size - 1;
        while (at && score < scores[at - 1]) {
            scores[at] = scores[at - 1];
            indices[at] = indices[at - 1];
            --at;
        }
        scores[at] = score;
        indices[at] = i;
    }
}

static lpc_update quantize(const frame_analysis *frame, const lpc_spectral_vector seed,
                           bool endpoint, bool predictive, unsigned bonus)
{
    const unsigned entries = 1u << lpc_stage_bits;
    const int16_t (*book)[spectral_order] = base_book(endpoint, frame->voiced, predictive);
    const int16_t (*fine)[spectral_order] = book + entries;
    lpc_spectral_vector target;
    for (unsigned j = 0; j < spectral_order; ++j)
        target[j] = frame->envelope[j] - seed[j];

    unsigned candidates[lpc_beam_size] = {0};
    first_stage_candidates(candidates, target, book, entries);
    lpc_update best = {0};
    uint64_t best_error = UINT64_MAX;
    for (unsigned i = 0; i < lpc_beam_size; ++i) {
        lpc_update trial = {.predictive = predictive};
        trial.indices[0] = candidates[i];
        const int16_t *coarse = book[trial.indices[0]];
        lpc_spectral_vector residual;
        for (unsigned j = 0; j < spectral_order; ++j)
            residual[j] = target[j] - coarse[j];
        trial.indices[1] = lpc12_search_weighted(residual, fine, entries, frame->weights);
        const int16_t *detail = fine[trial.indices[1]];
        for (unsigned j = 0; j < spectral_order; ++j)
            trial.envelope[j] = seed[j] + coarse[j] + detail[j];
        const int16_t (*last)[spectral_order] = fine + entries;
        for (unsigned j = 0; j < spectral_order; ++j)
            residual[j] -= detail[j];
        trial.indices[2] = lpc12_search_weighted(residual, last, entries, frame->weights);
        for (unsigned j = 0; j < spectral_order; ++j)
            trial.envelope[j] += last[trial.indices[2]][j];
        refine_lpc(frame, &trial, endpoint, bonus);
        const uint64_t error = lpc12_weighted_error(frame->envelope, trial.envelope, frame->weights);
        if (error < best_error) {
            best_error = error;
            best = trial;
        }
    }
    return best;
}

static lpc_update choose_lpc(const frame_analysis *frame, const lpc_spectral_vector seed,
                             bool endpoint, bool allow_prediction, unsigned bonus)
{
    const lpc_spectral_vector zero = {0};
    lpc_update absolute = quantize(frame, zero, endpoint, false, bonus);
    if (!allow_prediction || !frame->envelope[0])
        return absolute;
    const lpc_update predicted = quantize(frame, seed, endpoint, true, bonus);
    return lpc12_weighted_error(frame->envelope, predicted.envelope, frame->weights) <
        lpc12_weighted_error(frame->envelope, absolute.envelope, frame->weights) ?
        predicted : absolute;
}

static void pack_lpc(uint8_t *packet, unsigned *at, const lpc_update *update, bool endpoint,
                     unsigned bonus)
{
    const unsigned *widths = stage_widths(endpoint);
    const unsigned count = stage_count(endpoint);
    rsvc_pack(packet, at, update->predictive, 1);
    for (unsigned stage = 0; stage < count; ++stage)
        rsvc_pack(packet, at, update->indices[stage], widths[stage]);
    if (bonus)
        rsvc_pack(packet, at, update->extra, bonus);
}

static void unpack_lpc(const uint8_t *packet, unsigned *at, lpc_spectral_vector envelope,
                       const lpc_spectral_vector seed, bool endpoint, bool voiced, unsigned bonus)
{
    const bool predictive = rsvc_unpack(packet, at, 1) != 0;
    const unsigned *widths = stage_widths(endpoint);
    const unsigned count = stage_count(endpoint);
    const int16_t (*book)[spectral_order] = base_book(endpoint, voiced, predictive);
    if (predictive)
        memcpy(envelope, seed, sizeof(lpc_spectral_vector));
    else
        memset(envelope, 0, sizeof(lpc_spectral_vector));
    for (unsigned stage = 0; stage < count; ++stage) {
        const unsigned index = (unsigned)rsvc_unpack(packet, at, widths[stage]);
        for (unsigned j = 0; j < spectral_order; ++j)
            envelope[j] += book[index][j];
        book += 1u << widths[stage];
    }
    lpc12_bound(envelope);
    if (bonus) {
        const unsigned index = (unsigned)rsvc_unpack(packet, at, bonus);
        const int16_t *row = bonus_book(endpoint, voiced, predictive, bonus)[index];
        for (unsigned j = 0; j < spectral_order; ++j)
            envelope[j] += row[j];
        lpc12_bound(envelope);
    }
}

#include "lpc_bend.h"

static void encode_packet(rsvc1200_encoder *state, const frame_analysis frames[frames_per_packet],
                          uint8_t packet[packet_bytes])
{
    bool voiced[frames_per_packet];
    for (unsigned i = 0; i < frames_per_packet; ++i)
        voiced[i] = frames[i].voiced;
    unsigned at = 0;
    memset(packet, 0, packet_bytes);
    for (unsigned i = 0; i < frames_per_packet; ++i)
        rsvc_pack(packet, &at, voiced[i], 1);
    pack_pitch(packet, &at, frames);
    pack_pitch(packet, &at, frames + 2);
    const unsigned reference = gain_reference(frames);
    rsvc_pack(packet, &at, reference, gain_bits);
    rsvc_pack(packet, &at, gain_vector(frames, (int)reference), gain_vector_bits);

    unsigned bonus[lpc_updates];
    spectral_bonuses(voiced, bonus);

    encode_bend(state, frames, bonus, packet, &at);
}

static void unpack_frames(rsvc1200_decoder *state, const uint8_t packet[packet_bytes],
                          synthesis_frame frames[frames_per_packet])
{
    unsigned at = 0;
    bool voiced[frames_per_packet];
    for (unsigned i = 0; i < frames_per_packet; ++i)
        frames[i].voiced = voiced[i] = rsvc_unpack(packet, &at, 1) != 0;
    unpack_pitch(packet, &at, frames);
    unpack_pitch(packet, &at, frames + 2);
    const int reference = rsvc_unpack(packet, &at, gain_bits);
    const unsigned gains = (unsigned)rsvc_unpack(packet, &at, gain_vector_bits);
    frames[frames_per_packet - 1].gain = (unsigned)reference;
    for (unsigned i = 0; i < gain_shape_frames; ++i)
        frames[i].gain = clamp_gain(reference + gain_vectors[gains][i]);

    unsigned bonus[lpc_updates];
    spectral_bonuses(voiced, bonus);
    unpack_bend(state, packet, &at, frames, bonus);
}

void rsvc1200_encoder_init(rsvc1200_encoder *state)
{
    rsvc_init_encoder(state, lpc_endpoint_mean);
}

void rsvc1200_decoder_init(rsvc1200_decoder *state)
{
    rsvc_init_decoder(state, lpc_endpoint_mean);
}

void rsvc1200_encode(rsvc1200_encoder *state, uint8_t *packet, const int16_t *pcm)
{
    frame_analysis frames[frames_per_packet];
    for (unsigned i = 0; i < frames_per_packet; ++i)
        frames[i] = analyze_frame(state, pcm + i * frame_samples);
    encode_packet(state, frames, packet);
}

void rsvc1200_decode(rsvc1200_decoder *state, int16_t *pcm, const uint8_t *packet)
{
    synthesis_frame frames[frames_per_packet];
    unpack_frames(state, packet, frames);
    for (unsigned i = 0; i < frames_per_packet; ++i)
        synthesize_frame(state, frames[i].envelope, frames[i].pitch, frames[i].gain,
                         frames[i].voiced, pcm + i * frame_samples, true);
}
