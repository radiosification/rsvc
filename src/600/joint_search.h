/* SPDX-License-Identifier: GPL-3.0-only */
#pragma once

/* Search the shortlisted coarse vectors with the jointly fitted fine books. */
static void learned_fine_weights(const struct frame *frame, const float *frequencies,
                                 const float *weights, float metric[3][GRID])
{
    for (int band = 0; band < GRID; band++) {
        const float middle = 1.25f * frame->shape[band];
        const float end = frame->shape[GRID + band];
        float base = weights[band] * weights[band];
        /* The base metric peaks near 1.5 kHz. Preserve more detail at
         * either end of the grid when choosing voiced codewords. */
        if (frame->voiced) {
            const float low = 1.0f + 0.38f * limit_spectrum((0.98f - frequencies[band]) / 0.62f, 0.0f, 1.0f);
            const float high = 1.0f + 0.28f * limit_spectrum((frequencies[band] - 2.1f) / 1.1f, 0.0f, 1.0f);
            base *= low * low;
            base *= high * high;
        }
        const float consonant = frame->voiced ? 1.0f :
            1.0f + 0.35f * limit_spectrum((frequencies[band] - 1.6f) / 1.3f, 0.0f, 1.0f);
        /* The quantizer's stored midpoint has a 1.25x reconstruction
         * scale. Evaluate both anchors in decoded log-spectrum units. */
        const float middle_weight = base * consonant *
            (0.85f + limit_spectrum(0.03f * (middle + 12.0f), 0.0f, 0.7f));
        const float end_weight = base * consonant *
            (0.85f + limit_spectrum(0.03f * (end + 12.0f), 0.0f, 0.7f));
        const float motion_weight = 0.24f * base * consonant *
            limit_spectrum(fabsf(end - middle) / 9.0f, 0.15f, 1.25f);
        metric[0][band] = middle_weight;
        metric[1][band] = end_weight;
        metric[2][band] = motion_weight;
    }
}

static float learned_fine_error(const int16_t *row, const float *target,
                                const float metric[3][GRID])
{
    float error = 0.0f;
    for (int band = 0; band < GRID; band++) {
        const float middle = 1.25f * (target[band] - (float)row[band] * (1.0f / 256.0f));
        const float end = target[GRID + band] - (float)row[GRID + band] * (1.0f / 256.0f);
        const float motion = end - middle;
        error += metric[0][band] * middle * middle + metric[1][band] * end * end +
                 metric[2][band] * motion * motion;
    }
    return error;
}

static void joint_prediction(struct frame *frame, int index, enum Allocation mode)
{
    frame->innovation_scale = 0.0f;
    if (index)
        prepare_spectrum_prediction(frame, mode);
}

static void choose_learned_joint(struct frame frames[FRAMES], enum Allocation mode,
                                 const float *frequencies, float *weights,
                                 struct MBEST *shortlist)
{
    for (int i = 0; i < FRAMES; i++) {
        struct frame *frame = frames + i;
        if (skips_spectrum(frame))
            continue;
        const struct spectral_codebook *books = shape_books(frame, mode);
        const int bank = learned_fine_bank(frame);
        const int16_t *fine = learned_fine_books[bank];
        float metric[3][GRID];
        learned_fine_weights(frame, frequencies, weights, metric);

        for (int j = 0; j < shortlist->entries; j++)
            shortlist->list[j].error = INFINITY;
        int indices[MBEST_STAGES] = {0};
        search_coarse_codebook(books, frame->shape, weights, shortlist, indices);

        float best_error = INFINITY;
        int best_coarse = 0, best_fine = 0;
        for (int j = 0; j < shortlist->entries && isfinite(shortlist->list[j].error); j++) {
            frame->first = shortlist->list[j].index[0];
            joint_prediction(frame, i, mode);
            float target[SHAPE_DIM];
            packet_fine_target(frame, books, target);
            const float scale = frame->innovation_scale > 0.0f ? frame->innovation_scale : 1.0f;
            for (int row = 0; row < books[1].m; row++) {
                const float error = scale * scale * learned_fine_error(fine + row * SHAPE_DIM, target, metric);
                if (error < best_error) {
                    best_error = error;
                    best_coarse = frame->first;
                    best_fine = row;
                }
            }
        }
        frame->first = best_coarse;
        frame->second = best_fine;
        frame->base_error = best_error;
        joint_prediction(frame, i, mode);
    }
}

static void refine_with_following_shape(struct frame frames[FRAMES], enum Allocation mode,
                                        const float *frequencies, const float *weights)
{
    for (int i = 0; i < FRAMES; ++i) {
        struct frame *frame = frames + i;
        if (!frame->voiced)
            continue;
        joint_prediction(frame, i, mode);
        if (i + 1 < FRAMES)
            add_following_voiced_shape(frame, frame + 1, mode);
        const struct spectral_codebook *book = shape_books(frame, mode);
        const int16_t *fine = learned_fine_books[learned_fine_bank(frame)];
        float target[SHAPE_DIM], metric[3][GRID];
        packet_fine_target(frame, book, target);
        learned_fine_weights(frame, frequencies, weights, metric);
        float best = INFINITY;
        for (int row = 0; row < book[1].m; ++row) {
            const float error = learned_fine_error(fine + row * SHAPE_DIM, target, metric);
            if (error < best) {
                best = error;
                frame->second = row;
            }
        }
        frame->base_error = best;
    }
}
