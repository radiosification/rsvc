/* SPDX-License-Identifier: GPL-3.0-or-later */

enum { mixed_pair_entries = 1 << pitch_delta_bits };
#include <books_mixed_pair.h>

static unsigned mixed_pair_bank(unsigned pair, bool first_voiced)
{
    return 2 * pair + first_voiced;
}

static void refine_mixed_envelope(lpc_spectral_vector out, const lpc_spectral_vector base,
                                  const int16_t correction[spectral_order])
{
    for (unsigned j = 0; j < spectral_order; ++j)
        out[j] = base[j] + correction[j];
    lpc12_bound(out);
}

static void pack_mixed_pairs(uint8_t *packet, unsigned *at, const frame_analysis frames[frames_per_packet],
                             lpc_spectral_vector decoded[frames_per_packet],
                             const unsigned bonus[lpc_updates])
{
    for (unsigned pair = 0; pair < lpc_updates; ++pair) {
        if (bonus[pair] != pitch_delta_bits)
            continue;
        const unsigned first = 2 * pair;
        const unsigned bank = mixed_pair_bank(pair, frames[first].voiced);
        unsigned best = 0;
        uint64_t best_error = UINT64_MAX;
        for (unsigned k = 0; k < mixed_pair_entries; ++k) {
            uint64_t error = 0;
            for (unsigned i = 0; i < 2; ++i) {
                lpc_spectral_vector refined;
                refine_mixed_envelope(refined, decoded[first + i], mixed_pair_books[bank][k][i]);
                error += lpc12_weighted_error(frames[first + i].envelope, refined, frames[first + i].weights);
            }
            if (error < best_error) {
                best = k;
                best_error = error;
            }
        }
        rsvc_pack(packet, at, best, pitch_delta_bits);
    }
}

static void unpack_mixed_pairs(const uint8_t *packet, unsigned *at, synthesis_frame frames[frames_per_packet],
                               const unsigned bonus[lpc_updates])
{
    for (unsigned pair = 0; pair < lpc_updates; ++pair) {
        if (bonus[pair] != pitch_delta_bits)
            continue;
        const unsigned first = 2 * pair;
        const unsigned bank = mixed_pair_bank(pair, frames[first].voiced);
        const unsigned index = (unsigned)rsvc_unpack(packet, at, pitch_delta_bits);
        for (unsigned i = 0; i < 2; ++i)
            refine_mixed_envelope(frames[first + i].envelope, frames[first + i].envelope,
                                  mixed_pair_books[bank][index][i]);
    }
}
