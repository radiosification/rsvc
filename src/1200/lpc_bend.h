/* SPDX-License-Identifier: GPL-3.0-or-later */

#include "lpc_mixed_pair.h"

static unsigned bend_bank(bool first_voiced, bool second_voiced)
{
    return 2u * first_voiced + second_voiced;
}

static void bend_predict(lpc_spectral_vector midpoint, const lpc_spectral_vector start,
                         const lpc_spectral_vector end)
{
    for (unsigned i = 0; i < spectral_order; ++i)
        midpoint[i] = (start[i] + end[i] + 1) / 2;
}

static void bend_target(lpc_spectral_vector target, uint8_t weights[spectral_order],
                        const frame_analysis frames[frames_per_packet],
                        const lpc_spectral_vector start, const lpc_spectral_vector end)
{
    for (unsigned i = 0; i < spectral_order; ++i) {
        const int first = 1 << frames[1].weights[i];
        const int second = 1 << frames[2].weights[i];
        const int left = 9 * frames[1].envelope[i] - 4 * start[i] - end[i];
        const int right = 9 * frames[2].envelope[i] - start[i] - 4 * end[i];
        /* Solve the weighted least-squares fit of the quadratic control point. */
        target[i] = (first * left + second * right) / (4 * (first + second));
        weights[i] = first >= second ? frames[1].weights[i] : frames[2].weights[i];
    }
    lpc12_bound(target);
}

static void bend_control(lpc_spectral_vector control, const lpc_spectral_vector midpoint,
                         const int16_t coarse[spectral_order], const int16_t fine[spectral_order])
{
    for (unsigned i = 0; i < spectral_order; ++i)
        control[i] = midpoint[i] + coarse[i] + fine[i];
    lpc12_bound(control);
}

static void bend_interpolate(lpc_spectral_vector first, lpc_spectral_vector second,
                             const lpc_spectral_vector start, const lpc_spectral_vector control,
                             const lpc_spectral_vector end)
{
    /* Quadratic Bézier samples at 1/3 and 2/3. Convex weights preserve LSP spacing. */
    for (unsigned i = 0; i < spectral_order; ++i) {
        first[i] = (4 * start[i] + 4 * control[i] + end[i] + 4) / 9;
        second[i] = (start[i] + 4 * control[i] + 4 * end[i] + 4) / 9;
    }
}

static void pack_bend(uint8_t *packet, unsigned *at, const frame_analysis frames[frames_per_packet],
                      const lpc_spectral_vector start, const lpc_spectral_vector end,
                      const lpc_spectral_vector midpoint, const lpc_spectral_vector target,
                      const uint8_t weights[spectral_order], lpc_spectral_vector *interior)
{
    const int16_t (*book)[spectral_order] = bend_books[bend_bank(frames[1].voiced, frames[2].voiced)];
    const int16_t (*fine)[spectral_order] = book + bend_entries;
    lpc_spectral_vector residual;
    for (unsigned i = 0; i < spectral_order; ++i)
        residual[i] = target[i] - midpoint[i];
    unsigned candidates[lpc_beam_size] = {0};
    first_stage_candidates(candidates, residual, book, bend_entries);
    unsigned best_coarse = 0, best_fine = 0;
    uint64_t best_error = UINT64_MAX;
    for (unsigned i = 0; i < lpc_beam_size; ++i) {
        const unsigned coarse_index = candidates[i];
        const int16_t *coarse = book[coarse_index];
        lpc_spectral_vector detail;
        for (unsigned j = 0; j < spectral_order; ++j)
            detail[j] = residual[j] - coarse[j];
        const unsigned fine_index = lpc12_search_weighted(detail, fine, bend_entries, weights);
        lpc_spectral_vector control, first, second;
        bend_control(control, midpoint, coarse, fine[fine_index]);
        bend_interpolate(first, second, start, control, end);
        const uint64_t error = (uint64_t)lpc12_weighted_error(frames[1].envelope, first, frames[1].weights)
                             + lpc12_weighted_error(frames[2].envelope, second, frames[2].weights);
        if (error < best_error) {
            best_coarse = coarse_index;
            best_fine = fine_index;
            best_error = error;
            if (interior) {
                memcpy(interior[0], first, sizeof first);
                memcpy(interior[1], second, sizeof second);
            }
        }
    }
    rsvc_pack(packet, at, best_coarse, bend_stage_bits);
    rsvc_pack(packet, at, best_fine, bend_stage_bits);
}

static unsigned endpoint_refinement_bits(unsigned bonus)
{
    if (bonus == pitch_delta_bits)
        return 0;
    return bonus;
}

static void encode_bend(rsvc1200_encoder *state, const frame_analysis frames[frames_per_packet],
                        const unsigned bonus[lpc_updates], uint8_t *packet, unsigned *at)
{
    lpc_spectral_vector seed, midpoint, target;
    const unsigned start_bits = endpoint_refinement_bits(bonus[0]);
    const unsigned end_bits = endpoint_refinement_bits(bonus[1]);
    lpc12_seed(seed, state->previous_endpoint, true);
    const lpc_update start = choose_lpc(&frames[0], seed, false, state->have_endpoint,
                                         start_bits);
    lpc12_seed(seed, start.envelope, true);
    const lpc_update end = choose_lpc(&frames[3], seed, true, true, end_bits);
    memcpy(state->previous_endpoint, end.envelope, sizeof state->previous_endpoint);
    state->have_endpoint = true;

    uint8_t weights[spectral_order];
    bend_predict(midpoint, start.envelope, end.envelope);
    bend_target(target, weights, frames, start.envelope, end.envelope);
    pack_lpc(packet, at, &start, false, start_bits);
    pack_lpc(packet, at, &end, true, end_bits);
    lpc_spectral_vector decoded[frames_per_packet];
    memcpy(decoded[0], start.envelope, sizeof decoded[0]);
    memcpy(decoded[3], end.envelope, sizeof decoded[3]);
    pack_bend(packet, at, frames, start.envelope, end.envelope, midpoint, target, weights, decoded + 1);
    pack_mixed_pairs(packet, at, frames, decoded, bonus);
}

static void unpack_bend(rsvc1200_decoder *state, const uint8_t *packet, unsigned *at,
                        synthesis_frame frames[frames_per_packet], const unsigned bonus[lpc_updates])
{
    lpc_spectral_vector seed, midpoint, control;
    lpc12_seed(seed, state->previous_endpoint, true);
    unpack_lpc(packet, at, frames[0].envelope, seed, false, frames[0].voiced,
               endpoint_refinement_bits(bonus[0]));
    lpc12_seed(seed, frames[0].envelope, true);
    unpack_lpc(packet, at, frames[3].envelope, seed, true, frames[3].voiced,
               endpoint_refinement_bits(bonus[1]));
    memcpy(state->previous_endpoint, frames[3].envelope, sizeof state->previous_endpoint);

    const unsigned coarse = (unsigned)rsvc_unpack(packet, at, bend_stage_bits);
    const unsigned fine = (unsigned)rsvc_unpack(packet, at, bend_stage_bits);
    const int16_t (*book)[spectral_order] = bend_books[bend_bank(frames[1].voiced, frames[2].voiced)];
    bend_predict(midpoint, frames[0].envelope, frames[3].envelope);
    bend_control(control, midpoint, book[coarse], book[bend_entries + fine]);
    bend_interpolate(frames[1].envelope, frames[2].envelope, frames[0].envelope,
                     control, frames[3].envelope);
    unpack_mixed_pairs(packet, at, frames, bonus);
}
