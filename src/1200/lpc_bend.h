/* SPDX-License-Identifier: GPL-3.0-only */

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

enum { bend_duration = 12, bend_weight_sum = bend_duration * bend_duration };

static void bend_basis(int basis[2][3], const bool voiced[frames_per_packet],
                       const unsigned gain[frames_per_packet])
{
    const int start_gain = (int)gain[0];
    const int gain_change = (int)gain[3] - start_gain;
    for (unsigned i = 0; i < 2; ++i) {
        int time = (int)(i + 1) * (bend_duration / 3);
        /* Move the interior sample toward the endpoint with matching
         * voicing, and follow large changes in the coded gain contour. */
        if (voiced[0] != voiced[3])
            time += voiced[i + 1] == voiced[0] ? -1 : 1;
        if (gain_change >= 6 || gain_change <= -6) {
            int error = ((int)gain[i + 1] - start_gain) * bend_duration - time * gain_change;
            if (gain_change < 0)
                error = -error;
            time += (error >= 3 * bend_duration) - (error <= -3 * bend_duration);
        }
        const int before = bend_duration - time;
        basis[i][0] = before * before;
        basis[i][1] = 2 * before * time;
        basis[i][2] = time * time;
    }
}

static void bend_target(lpc_spectral_vector target, uint8_t weights[spectral_order],
                        const frame_analysis frames[frames_per_packet],
                        const lpc_spectral_vector start, const lpc_spectral_vector end,
                        const int basis[2][3])
{
    const int *left = basis[0], *right = basis[1];
    for (unsigned i = 0; i < spectral_order; ++i) {
        const int first = 1 << frames[1].weights[i];
        const int second = 1 << frames[2].weights[i];
        const int p = bend_weight_sum * frames[1].envelope[i] - left[0] * start[i] - left[2] * end[i];
        const int q = bend_weight_sum * frames[2].envelope[i] - right[0] * start[i] - right[2] * end[i];
        /* Solve the weighted least-squares fit of the quadratic control point. */
        const int64_t numerator = (int64_t)(first * left[1] * p) + second * right[1] * q;
        const unsigned denominator = first * left[1] * left[1] + second * right[1] * right[1];
        /* Each component is at most 4 * 72 * 144 * 32000 in magnitude.
         * Divide the unsigned magnitude in one word, with the original truncation. */
        const uint32_t magnitude = (uint32_t)(numerator < 0 ? -numerator : numerator);
        const int32_t magnitude_quotient = (int32_t)(magnitude / denominator);
        target[i] = numerator < 0 ? -magnitude_quotient : magnitude_quotient;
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
                             const lpc_spectral_vector end, const int basis[2][3])
{
    const int *left = basis[0], *right = basis[1];
    /* Convex Bézier weights preserve LSP spacing. */
    for (unsigned i = 0; i < spectral_order; ++i) {
        first[i] = (left[0] * start[i] + left[1] * control[i] + left[2] * end[i] + bend_weight_sum / 2) /
                   bend_weight_sum;
        second[i] = (right[0] * start[i] + right[1] * control[i] + right[2] * end[i] + bend_weight_sum / 2) /
                    bend_weight_sum;
    }
}

/* The even and odd factored LPC polynomials are in quadrature.
 * Compute the inverse power shape in the log domain to keep small factors. */
/* Cosine, log2q(1 + cosine) and log2q(1 - cosine), with the same Q30
 * normalization used for the roots below. */
static const int32_t response_basis[][3] = {
    {1064185251, 65114, -446428},
    {1046954749, 64348, -348977},
    {1019878295, 63134, -282932},
    {973338484, 61008, -224052},
    {906590207, 57874, -175861},
    {821931342, 53743, -137117},
    {697339532, 47315, -99111},
    {524653063, 37616, -63409},
    {299564419, 23265, -30927},
    {0, 0, 0},
    {-347803679, -37010, 26529},
    {-684428797, -95922, 46623},
    {-936835454, -194733, 59307},
    {-1059170350, -406543, 64891},
};
enum { response_bins = sizeof response_basis / sizeof response_basis[0] };

static void packet_response_raw(const lpc_spectral_vector spectrum, int32_t value[response_bins])
{
    int32_t roots[spectral_order];
    for (unsigned j = 0; j < spectral_order; ++j) {
        const uint32_t angle = lsf_phase((unsigned)spectrum[j]);
        roots[j] = cosine(angle);
    }
    for (unsigned b = 0; b < response_bins; ++b) {
        const int32_t x = response_basis[b][0];
        int32_t even = response_basis[b][1];
        int32_t odd = response_basis[b][2];
        for (unsigned j = 0; j < spectral_order; j += 2) {
            const int32_t a = x - roots[j];
            const int32_t b = x - roots[j + 1];
            const uint32_t da = (uint32_t)(a < 0 ? -a : a);
            const uint32_t db = (uint32_t)(b < 0 ? -b : b);
            even += 2 * (log2q(da > 32 ? da : 32) - 30 * 65536);
            odd += 2 * (log2q(db > 32 ? db : 32) - 30 * 65536);
        }
        value[b] = -logadd(even, odd) / 64;
    }
}

static void packet_response(const lpc_spectral_vector spectrum, int32_t value[response_bins])
{
    packet_response_raw(spectrum, value);
    int32_t center = 0;
    for (unsigned b = 0; b < response_bins; ++b)
        center += value[b];
    center /= response_bins;
    for (unsigned b = 0; b < response_bins; ++b)
        value[b] -= center;
}

static uint64_t packet_response_error(const int32_t target[response_bins], const lpc_spectral_vector candidate,
                                      unsigned scale)
{
    int32_t value[response_bins];
    packet_response(candidate, value);
    uint64_t error = 0;
    for (unsigned b = 0; b < response_bins; ++b) {
        const int64_t delta = target[b] - value[b];
        const int g = target[b] > 0 ? target[b] / 32 : 0;
        const unsigned weight = 256 + (unsigned)(g < 384 ? g : 384);
        error += (uint64_t)(delta * delta) * weight;
    }
    return (error * scale) >> 28;
}

static unsigned search_bend(const frame_analysis frames[frames_per_packet],
                            const lpc_spectral_vector start, const lpc_spectral_vector end,
                            const lpc_spectral_vector midpoint, const lpc_spectral_vector target,
                            const uint8_t weights[spectral_order], lpc_spectral_vector interior[2],
                            const int basis[2][3])
{
    const int16_t (*book)[spectral_order] = bend_books[bend_bank(frames[1].voiced, frames[2].voiced)];
    const int16_t (*fine)[spectral_order] = book + bend_entries;
    lpc_spectral_vector residual;
    for (unsigned i = 0; i < spectral_order; ++i)
        residual[i] = target[i] - midpoint[i];
    unsigned candidates[lpc_beam_size] = {0};
    first_stage_candidates(candidates, residual, book, bend_entries, weights, bend_coarse);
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
        bend_interpolate(first, second, start, control, end, basis);
        const uint64_t error = (uint64_t)lpc12_weighted_error(frames[1].envelope, first, frames[1].weights)
                             + lpc12_weighted_error(frames[2].envelope, second, frames[2].weights);
        if (error < best_error) {
            best_coarse = coarse_index;
            best_fine = fine_index;
            best_error = error;
            memcpy(interior[0], first, sizeof first);
            memcpy(interior[1], second, sizeof second);
        }
    }
    return (best_coarse << bend_stage_bits) | best_fine;
}

static unsigned endpoint_refinement_bits(unsigned bonus)
{
    if (bonus == pitch_delta_bits)
        return 0;
    return bonus;
}

static uint64_t mixed_envelope_error(const frame_analysis frames[2],
                                     const lpc_spectral_vector decoded[2],
                                     const int32_t response[2][response_bins],
                                     unsigned bank, unsigned *index)
{
    uint64_t best = UINT64_MAX, next = UINT64_MAX;
    unsigned candidate[2] = {0, 0};
    for (unsigned k = 0; k < mixed_pair_entries; ++k) {
        uint64_t error = 0;
        for (unsigned i = 0; i < 2; ++i) {
            lpc_spectral_vector refined;
            refine_mixed_envelope(refined, decoded[i], mixed_pair_books[bank][k][i]);
            error += lpc12_weighted_error(frames[i].envelope, refined, frames[i].weights);
        }
        if (error < best) {
            next = best;
            best = error;
            candidate[1] = candidate[0];
            candidate[0] = k;
        } else if (error < next) {
            next = error;
            candidate[1] = k;
        }
    }
    const unsigned count = 1 + (next - best <= best * 300 / 1000);
    uint64_t chosen_error = UINT64_MAX, actual_error = UINT64_MAX;
    for (unsigned c = 0; c < count; ++c) {
        const unsigned k = candidate[c];
        const uint64_t lsf_error = c == 0 ? best : next;
        uint64_t spectral_error = 0;
        for (unsigned i = 0; i < 2; ++i) {
            lpc_spectral_vector refined;
            refine_mixed_envelope(refined, decoded[i], mixed_pair_books[bank][k][i]);
            spectral_error += packet_response_error(response[i], refined, 1750);
        }
        const uint64_t rank = lsf_error + spectral_error * 100 / 100;
        if (rank < chosen_error) {
            chosen_error = rank;
            actual_error = lsf_error + spectral_error;
            *index = k;
        }
    }
    return actual_error;
}

static uint64_t frame_response_error(const frame_analysis *frame,
                                     const int32_t response[response_bins], const lpc_spectral_vector envelope)
{
    return lpc12_weighted_error(frame->envelope, envelope, frame->weights)
           + packet_response_error(response, envelope, 1750);
}

static uint64_t endpoint_path_error(const frame_analysis frames[frames_per_packet],
                                    const int basis[2][3], const lpc_update *start,
                                    const lpc_update *end, unsigned *bend,
                                    lpc_spectral_vector decoded[frames_per_packet],
                                    const int32_t response[frames_per_packet][response_bins],
                                    const unsigned bonus[lpc_updates], unsigned mixed[lpc_updates],
                                    uint64_t endpoint_error)
{
    lpc_spectral_vector midpoint, target;
    uint8_t weights[spectral_order];
    memcpy(decoded[0], start->envelope, sizeof decoded[0]);
    memcpy(decoded[3], end->envelope, sizeof decoded[3]);
    bend_predict(midpoint, start->envelope, end->envelope);
    bend_target(target, weights, frames, start->envelope, end->envelope, basis);
    *bend = search_bend(frames, start->envelope, end->envelope, midpoint, target,
                        weights, decoded + 1, basis);
    uint64_t error = endpoint_error;
    for (unsigned pair = 0; pair < lpc_updates; ++pair) {
        const unsigned first = 2 * pair;
        if (bonus[pair] == pitch_delta_bits) {
            const unsigned bank = mixed_pair_bank(pair, frames[first].voiced);
            error += mixed_envelope_error(frames + first, decoded + first,
                                          response + first, bank, mixed + pair);
        } else {
            const unsigned interior = pair + 1;
            error += frame_response_error(frames + interior, response[interior], decoded[interior]);
        }
    }
    return error;
}

/* Relax the two interior errors to any shared Bézier control point.
 * Cross-multiply by the other curve's control coefficient to cancel it.
 * Cauchy-Schwarz then bounds the combined score using that difference. */
typedef struct {
    int start, end;
    int observed[spectral_order];
    uint32_t scale[spectral_order];
    unsigned margin;
} bend_error_bound;

static unsigned mixed_correction_limit(const bool voiced[frames_per_packet],
                                        const unsigned bonus[lpc_updates], unsigned pair)
{
    if (bonus[pair] != pitch_delta_bits)
        return 0;
    const unsigned bank = mixed_pair_bank(pair, voiced[2 * pair]);
    unsigned limit = 0;
    for (unsigned i = 0; i < mixed_pair_entries; ++i) {
        const int16_t *correction = mixed_pair_books[bank][i][1 - pair];
        for (unsigned j = 0; j < spectral_order; ++j) {
            const unsigned magnitude = correction[j] < 0 ? -correction[j] : correction[j];
            if (magnitude > limit)
                limit = magnitude;
        }
    }
    return limit;
}

static bend_error_bound bend_lower_bound(const frame_analysis frames[frames_per_packet],
                                         const unsigned bonus[lpc_updates], const int basis[2][3])
{
    const int *left = basis[0], *right = basis[1];
    const int a = right[1], b = left[1];
    bend_error_bound bound = {.start = a * left[0] - b * right[0],
                             .end = a * left[2] - b * right[2]};
    const bool voiced[frames_per_packet] = {frames[0].voiced, frames[1].voiced, frames[2].voiced, frames[3].voiced};
    /* Allow the half-unit Bézier rounding, the seven discarded LSF units
     * of magnitude, and any mixed-envelope displacement. Bounding an
     * already valid vector cannot increase its maximum displacement. */
    bound.margin = (a + b) * (7 * bend_weight_sum + bend_weight_sum / 2) +
        bend_weight_sum * (a * mixed_correction_limit(voiced, bonus, 0) +
                           b * mixed_correction_limit(voiced, bonus, 1));
    for (unsigned j = 0; j < spectral_order; ++j) {
        const unsigned w1 = 1u << frames[1].weights[j], w2 = 1u << frames[2].weights[j];
        bound.observed[j] = bend_weight_sum * (a * frames[1].envelope[j] - b * frames[2].envelope[j]);
        bound.scale[j] = ((1u << 20) * w1 * w2) / (a * a * w2 + b * b * w1);
    }
    return bound;
}

static bool bend_cannot_improve(const bend_error_bound *bound, const lpc_spectral_vector start,
                                 const lpc_spectral_vector end, uint64_t limit)
{
    uint64_t error = 0;
    for (unsigned j = 0; j < spectral_order; ++j) {
        const int difference = bound->observed[j] - bound->start * start[j] - bound->end * end[j];
        const unsigned distance = difference < 0 ? -difference : difference;
        if (distance > bound->margin) {
            const unsigned lower = (distance - bound->margin) / (8 * bend_weight_sum);
            error += ((uint64_t)lower * lower * bound->scale[j]) >> 20;
            if (error >= limit)
                return true;
        }
    }
    return false;
}

static void encode_bend(rsvc1200_encoder *state, const frame_analysis frames[frames_per_packet],
                        const unsigned bonus[lpc_updates], const int basis[2][3], uint8_t *packet, unsigned *at,
                        lpc_spectral_vector final[frames_per_packet])
{
    lpc_spectral_vector seed;
    const unsigned start_bits = endpoint_refinement_bits(bonus[0]);
    const unsigned end_bits = endpoint_refinement_bits(bonus[1]);
    const lpc_spectral_vector zero = {0};
    lpc_update start_options[2 * endpoint_choices], absolute_end[endpoint_choices];
    unsigned start_count = quantize_options(&frames[0], zero, false, false, start_bits,
                                            start_options);
    if (state->have_endpoint && frames[0].envelope[0]) {
        lpc12_seed(seed, state->previous_endpoint, true);
        start_count += quantize_options(&frames[0], seed, false, true, start_bits,
                                        start_options + start_count);
    }
    const unsigned absolute_count = quantize_options(&frames[3], zero, true, false, end_bits,
                                                      absolute_end);
    lpc_update start = start_options[0], end = absolute_end[0];
    unsigned best_mixed[lpc_updates] = {0};
    unsigned best_bend = 0;
    uint64_t best_error = UINT64_MAX;
    int32_t response[frames_per_packet][response_bins];
    for (unsigned i = 0; i < frames_per_packet; ++i)
        packet_response(frames[i].envelope, response[i]);
    const bool fixed_start = bonus[0] != pitch_delta_bits;
    const bool fixed_end = bonus[1] != pitch_delta_bits;
    uint64_t absolute_error[endpoint_choices] = {0};
    if (fixed_end)
        for (unsigned j = 0; j < absolute_count; ++j)
            absolute_error[j] = frame_response_error(frames + 3, response[3], absolute_end[j].envelope);
    const bend_error_bound interior_bound = bend_lower_bound(frames, bonus, basis);
    /* Rank each endpoint pair using the interior curve it actually codes. */
    for (unsigned i = 0; i < start_count; ++i) {
        const lpc_update *first = &start_options[i];
        const uint64_t start_error = fixed_start ? frame_response_error(frames, response[0], first->envelope) : 0;
        if (start_error >= best_error)
            continue;
        lpc_update end_options[2 * endpoint_choices];
        unsigned end_count = absolute_count;
        memcpy(end_options, absolute_end, absolute_count * sizeof *end_options);
        if (frames[3].envelope[0]) {
            lpc12_seed(seed, first->envelope, true);
            end_count += quantize_options(&frames[3], seed, true, true, end_bits,
                                          end_options + end_count);
        }
        for (unsigned j = 0; j < end_count; ++j) {
            const lpc_update *last = &end_options[j];
            const uint64_t end_error = j < absolute_count ? absolute_error[j] : fixed_end
                ? frame_response_error(frames + 3, response[3], last->envelope) : 0;
            const uint64_t endpoint_error = start_error + end_error;
            if (endpoint_error >= best_error ||
                (best_error != UINT64_MAX && bend_cannot_improve(&interior_bound, first->envelope,
                                                                 last->envelope, best_error - endpoint_error)))
                continue;
            lpc_spectral_vector decoded[frames_per_packet];
            unsigned bend;
            unsigned mixed[lpc_updates] = {0};
            const uint64_t error = endpoint_path_error(frames, basis, first, last, &bend,
                                                       decoded, response, bonus, mixed, endpoint_error);
            if (error < best_error) {
                best_error = error;
                start = *first;
                end = *last;
                best_bend = bend;
                memcpy(best_mixed, mixed, sizeof best_mixed);
                memcpy(final, decoded, frames_per_packet * sizeof final[0]);
            }
        }
    }
    memcpy(state->previous_endpoint, end.envelope, sizeof state->previous_endpoint);
    state->have_endpoint = true;

    pack_lpc(packet, at, &start, false, start_bits);
    pack_lpc(packet, at, &end, true, end_bits);
    rsvc_pack(packet, at, best_bend >> bend_stage_bits, bend_stage_bits);
    rsvc_pack(packet, at, best_bend & (bend_entries - 1), bend_stage_bits);
    for (unsigned pair = 0; pair < lpc_updates; ++pair) {
        if (bonus[pair] == pitch_delta_bits) {
            rsvc_pack(packet, at, best_mixed[pair], pitch_delta_bits);
            const unsigned first = 2 * pair;
            const unsigned bank = mixed_pair_bank(pair, frames[first].voiced);
            for (unsigned i = 0; i < 2; ++i)
                refine_mixed_envelope(final[first + i], final[first + i], mixed_pair_books[bank][best_mixed[pair]][i]);
        }
    }
}

static void unpack_bend(rsvc1200_decoder *state, const uint8_t *packet, unsigned *at,
                        synthesis_frame frames[frames_per_packet], const unsigned bonus[lpc_updates],
                        const int basis[2][3])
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
                     control, frames[3].envelope, basis);
    unpack_mixed_pairs(packet, at, frames, bonus);
}
