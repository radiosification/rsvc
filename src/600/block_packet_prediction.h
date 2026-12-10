/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef CODEC2_BLOCK_PACKET_PREDICTION_H
#define CODEC2_BLOCK_PACKET_PREDICTION_H

#ifdef BLOCK_PACKET_PREDICTION_FIT
#include "block_packet_prediction_tables.h"
#endif

enum { PREDICTOR_TERMS = 3, PREDICTION_BANDS = 5 };
struct prediction_input {
    float term[PREDICTOR_TERMS][GRID];
    float distance;
};

static int packet_prediction_eligible(const struct frame *frame)
{
    const struct frame *prior = frame - 1;
    if (prior->voiced != frame->voiced)
        return 0;
    const int *before = block_gain_db10[prior->voiced][prior->gain];
    const int *current = block_gain_db10[frame->voiced][frame->gain];
    return before[1] >= 75 && current[0] >= 75 && abs(before[1] - current[0]) <= 100 &&
           abs(current[0] - current[1]) <= 135 && (!frame->voiced || abs(prior->pitch - frame->pitch) <= 4);
}

static int packet_prediction_context(const struct frame *frame, struct prediction_input *input,
                                     enum Allocation mode)
{
    if (!packet_prediction_eligible(frame))
        return 0;

    const struct frame *prior = frame - 1;
    const struct spectral_codebook *previous_books = shape_books(prior, mode);
    const struct spectral_codebook *current_books = shape_books(frame, mode);
    float previous_buffer[SHAPE_DIM], current_buffer[SHAPE_DIM], fine_buffer[SHAPE_DIM];
    const float *previous_coarse = coarse_codeword(previous_books, prior->first, previous_buffer);
    const float *current_coarse = coarse_codeword(current_books, frame->first, current_buffer);
    const float *previous_fine = fine_codeword(previous_books + 1, prior, mode, fine_buffer);
    float distance = 0.0f;
    for (int k = 0; k < GRID; k++) {
        const float coarse_change = previous_coarse[GRID + k] - current_coarse[GRID + k];
        input->term[0][k] = previous_fine[GRID + k];
        input->term[1][k] = coarse_change;
        input->term[2][k] = previous_fine[GRID + k] - 1.25f * previous_fine[k];
        distance += coarse_change * coarse_change;
    }
    input->distance = distance / GRID;
    return input->distance <= 100.0f;
}

enum { voiced_terms = 4, voiced_bands = 6 };

static bool voiced_prediction_terms(const struct frame *frame, enum Allocation mode,
                                    const float current[SHAPE_DIM], float input[voiced_terms][GRID])
{
    if (!frame->voiced || !packet_prediction_eligible(frame))
        return false;
    const struct frame *prior = frame - 1;
    const struct spectral_codebook *book = shape_books(prior, mode);
    float coarse_buffer[SHAPE_DIM], fine_buffer[SHAPE_DIM];
    const float *coarse = coarse_codeword(book, prior->first, coarse_buffer);
    const float *fine = fine_codeword(book + 1, prior, mode, fine_buffer);
    float change = 0.0f;
    for (int k = 0; k < GRID; ++k) {
        const float distance = coarse[GRID + k] - 1.25f * current[k];
        input[0][k] = fine[GRID + k];
        input[1][k] = distance;
        input[2][k] = fine[GRID + k] - 1.25f * fine[k];
        input[3][k] = current[GRID + k] - 1.25f * current[k];
        change += distance * distance;
    }
    return change <= 50.0f * GRID;
}

#include "voiced_prediction.h"

static void apply_voiced_prediction(struct frame *frame, enum Allocation mode)
{
    const struct spectral_codebook *book = shape_books(frame, mode);
    float expanded[SHAPE_DIM], input[voiced_terms][GRID];
    const float *coarse = coarse_codeword(book, frame->first, expanded);
    if (!voiced_prediction_terms(frame, mode, coarse, input))
        return;
    const float (*coefficients)[voiced_bands][voiced_terms] = voiced_prediction[frame->full_shape];
    for (int anchor = 0; anchor < 2; ++anchor) {
        float pred[GRID], mean = 0.0f;
        for (int k = 0; k < GRID; ++k) {
            const int label = k * voiced_bands / GRID;
            pred[k] = 0.0f;
            for (int j = 0; j < voiced_terms; ++j)
                pred[k] += coefficients[anchor][label][j] * input[j][k];
            mean += pred[k];
        }
        mean /= GRID;
        for (int k = 0; k < GRID; ++k)
            frame->spectrum_prediction[anchor * GRID + k] = (anchor ? 1.0f : 0.8f) *
                limit_spectrum(pred[k] - mean, -5.00f, 5.00f);
    }
    frame->innovation_scale = 1.0f;
}

static void centre_prediction(float prediction[GRID], float anchor_scale)
{
    float mean = 0.0f;
    for (int k = 0; k < GRID; k++)
        mean += prediction[k];
    mean /= GRID;
    for (int k = 0; k < GRID; k++)
        prediction[k] = anchor_scale * limit_spectrum(prediction[k] - mean, -7.0f, 7.0f);
}

static void prepare_spectrum_prediction(struct frame *frame, enum Allocation mode)
{
    if (mode == COARSE_GAIN_PACKET_PREDICT_UNVOICED && frame->voiced) {
        apply_voiced_prediction(frame, mode);
        return;
    }
#ifdef BLOCK_PREDICTIVE_INNOVATIONS
    if (innovation_book_mode(mode) && frame->voiced)
        return;
#endif
    if ((mode == COARSE_GAIN_PACKET_PREDICT_VOICED || mode == COARSE_GAIN_PACKET_PREDICT_FITTED_VOICED)
        && !frame->voiced)
        return;
    if ((mode == COARSE_GAIN_PACKET_PREDICT_UNVOICED || mode == COARSE_GAIN_PACKET_PREDICT_ADAPTIVE_UV ||
         mode == COARSE_GAIN_PACKET_PREDICT_FITTED_UV || mode == COARSE_GAIN_PACKET_PREDICT_FITTED_EARLY_UV ||
         mode == COARSE_GAIN_PACKET_PREDICT_FACTOR_UV || mode == COARSE_GAIN_PACKET_PREDICT_FACTOR_FITTED_UV) &&
        frame->voiced)
        return;
    struct prediction_input input;
    if (!packet_prediction_context(frame, &input, mode))
        return;

    float *middle = frame->spectrum_prediction;
    float *end = middle + GRID;
#ifdef BLOCK_PACKET_PREDICTION_FIT
    if ((mode >= COARSE_GAIN_PACKET_PREDICT_FITTED && mode <= COARSE_GAIN_PACKET_PREDICT_FITTED_EARLY_UV) ||
        mode == COARSE_GAIN_PACKET_PREDICT_FACTOR_FITTED_UV) {
        const int early_only = mode == COARSE_GAIN_PACKET_PREDICT_FITTED_EARLY ||
                               mode == COARSE_GAIN_PACKET_PREDICT_FITTED_EARLY_UV ||
                               mode == COARSE_GAIN_PACKET_PREDICT_FACTOR_FITTED_UV;
        const float (*coefficient)[PREDICTION_BANDS][PREDICTOR_TERMS] =
            packet_prediction_coefficients[frame->voiced][input.distance > 25.0f];
        for (int k = 0; k < GRID; k++) {
            const int band = k * PREDICTION_BANDS / GRID;
            middle[k] = end[k] = 0.0f;
            for (int j = 0; j < PREDICTOR_TERMS; j++) {
                middle[k] += input.term[j][k] * coefficient[0][band][j];
                if (!early_only)
                    end[k] += input.term[j][k] * coefficient[1][band][j];
            }
        }
        centre_prediction(middle, 0.8f);
        if (!early_only)
            centre_prediction(end, 1.0f);
        frame->innovation_scale = mode == COARSE_GAIN_PACKET_PREDICT_FITTED_SCALED ? 0.88f : 1.0f;
        return;
    }
#endif

    const int adaptive = mode == COARSE_GAIN_PACKET_PREDICT_ADAPTIVE ||
                         mode == COARSE_GAIN_PACKET_PREDICT_ADAPTIVE_UV ||
                         mode == COARSE_GAIN_PACKET_PREDICT_FACTOR_UV;
    if (!adaptive && input.distance > (mode == COARSE_GAIN_PACKET_PREDICT_STRONG ? 64.0f : 36.0f))
        return;
    const float stability = adaptive ? 1.0f - 0.008f * input.distance : 1.0f;
    const float carry = mode == COARSE_GAIN_PACKET_PREDICT_STRONG ? 0.72f : 0.48f;
    const float coarse = mode == COARSE_GAIN_PACKET_PREDICT_RESIDUAL ? 0.0f : 0.42f;
    const float motion = mode == COARSE_GAIN_PACKET_PREDICT_MOTION ? 0.46f : 0.0f;
    for (int k = 0; k < GRID; k++) {
        const float shared = input.term[0][k] + coarse * input.term[1][k];
        middle[k] = stability * (carry * shared + motion * input.term[2][k]);
        end[k] = stability * (0.63f * carry * shared + 0.76f * motion * input.term[2][k]);
    }
    centre_prediction(middle, 0.8f);
    centre_prediction(end, 1.0f);
    frame->innovation_scale = mode == COARSE_GAIN_PACKET_PREDICT_STRONG ? 0.86f : 1.0f;
}

static void packet_fine_target(const struct frame *frame, const struct spectral_codebook *book, float target[SHAPE_DIM])
{
    float coarse_buffer[SHAPE_DIM];
    const float *coarse = coarse_codeword(book, frame->first, coarse_buffer);
    if (frame->innovation_scale > 0.0f) {
        for (int k = 0; k < SHAPE_DIM; k++)
            target[k] = (frame->shape[k] - coarse[k] - frame->spectrum_prediction[k]) / frame->innovation_scale;
    } else {
        for (int k = 0; k < SHAPE_DIM; k++)
            target[k] = frame->shape[k] - coarse[k];
    }
}

static void apply_frame_spectrum_prediction(struct frame *frame, enum Allocation mode, float *weights)
{
    prepare_spectrum_prediction(frame, mode);
    if (!weights || frame->innovation_scale <= 0.0f)
        return;
    const struct spectral_codebook *books = shape_books(frame, mode);
    float target[SHAPE_DIM];
    packet_fine_target(frame, books, target);
#ifdef BLOCK_PREDICTIVE_INNOVATIONS
    if (innovation_book_mode(mode)) {
        if (mode >= COARSE_GAIN_INNOVATION_JOINT) {
            frame->second = search_joint_innovation(books + 1, mode, target, weights);
        } else {
            const struct shape_factorization factors = innovation_factors(books + 1, frame, mode);
            float error;
            frame->second = search_shape_factors(&factors, target, weights, &error);
        }
        return;
    }
#endif
#ifdef BLOCK_FACTORED_SHAPE
    if (factored_shape_active(frame, mode)) {
        struct MBEST_LIST entry = {.error = INFINITY};
        struct MBEST best = {.entries = 1, .list = &entry};
        int index[MBEST_STAGES] = {0};
        search_factored_shape(books + 1, frame, mode, target, weights, &best, index);
        frame->second = entry.index[0];
        return;
    }
#endif
    frame->second = nearest(books[1].cb, books[1].m, target, weights, SHAPE_DIM);
}

static void add_following_voiced_shape(struct frame *frame, const struct frame *following, enum Allocation mode)
{
    if (mode != COARSE_GAIN_PACKET_PREDICT_UNVOICED || !frame->voiced || !packet_prediction_eligible(following))
        return;
    const struct spectral_codebook *book = shape_books(frame, mode);
    const struct spectral_codebook *next_book = shape_books(following, mode);
    float current_shape[SHAPE_DIM], next_shape[SHAPE_DIM], difference[GRID];
    const float *current = coarse_codeword(book, frame->first, current_shape);
    const float *next = coarse_codeword(next_book, following->first, next_shape);
    float variance = 0.0f, center = 0.0f;
    for (int k = 0; k < GRID; ++k) {
        difference[k] = 1.25f * next[k] - current[GRID + k];
        center += difference[k];
        variance += difference[k] * difference[k];
    }
    center /= GRID;
    variance = variance / GRID - center * center;
    if (variance >= 48.0f)
        return;
    const float correction = 0.17f * limit_spectrum((48.0f - variance) / 40.0f, 0.0f, 1.0f);
    if (frame->innovation_scale <= 0.0f) {
        memset(frame->spectrum_prediction, 0, sizeof frame->spectrum_prediction);
        frame->innovation_scale = 1.0f;
    }
    for (int k = 0; k < GRID; ++k) {
        const float delta = correction * limit_spectrum(difference[k] - center, -7.0f, 7.0f);
        frame->spectrum_prediction[k] += 0.26f * delta;
        frame->spectrum_prediction[GRID + k] += delta;
    }
}

static void apply_packet_spectrum_prediction(struct frame frames[FRAMES], enum Allocation mode, float *weights)
{
    if (!packet_spectrum_prediction(mode))
        return;
    for (int i = 0; i < FRAMES; ++i) {
        if (i)
            apply_frame_spectrum_prediction(frames + i, mode, weights);
        if (i + 1 < FRAMES)
            add_following_voiced_shape(frames + i, frames + i + 1, mode);
    }
}

#ifdef BLOCK_PREDICTION_SEARCH_DEPTH
enum { PREDICTION_ALTERNATIVES = BLOCK_PREDICTION_SEARCH_DEPTH - 1 };
_Static_assert(PREDICTION_ALTERNATIVES > 0 && PREDICTION_ALTERNATIVES < NEWAMP1_VQ_MBEST_DEPTH,
               "prediction search depth must fit the existing coarse shortlist");

static void collect_prediction_alternatives(const struct frame *frame, const struct MBEST *coarse,
                                            int alternatives[PREDICTION_ALTERNATIVES])
{
    int count = 0;
    for (int i = 0; i < coarse->entries && count < PREDICTION_ALTERNATIVES; i++) {
        const struct MBEST_LIST *candidate = coarse->list + i;
        if (isfinite(candidate->error) && candidate->index[0] != frame->first)
            alternatives[count++] = candidate->index[0];
    }
    while (count < PREDICTION_ALTERNATIVES)
        alternatives[count++] = -1;
}

static void search_packet_spectrum_prediction(struct frame frames[FRAMES], enum Allocation mode,
                                              float weights[SHAPE_DIM],
                                              const int alternatives[FRAMES][PREDICTION_ALTERNATIVES])
{
    for (int i = 1; i < FRAMES; i++) {
        struct frame *frame = frames + i;
        if (frame->voiced || !packet_prediction_eligible(frame))
            continue;

        apply_frame_spectrum_prediction(frame, mode, weights);
        const int original_predicted = frame->innovation_scale > 0.0f;
        const struct spectral_codebook *books = shape_books(frame, mode);
        float target[SHAPE_DIM];
        packet_fine_target(frame, books, target);
        const float *fine = books[1].cb + SHAPE_DIM * frame->second;
        float error = 0.0f;
        for (int k = 0; k < SHAPE_DIM; k++) {
            const float delta = fine[k] - target[k];
            error += delta * weights[k] * delta * weights[k];
        }

        struct frame selected = *frame;
        struct MBEST_LIST entry = {.error = error};
        struct MBEST best = {.entries = 1, .list = &entry};
        int indices[MBEST_STAGES] = {0};
        for (int j = 0; j < PREDICTION_ALTERNATIVES && alternatives[i][j] >= 0; j++) {
            frame->first = alternatives[i][j];
            frame->innovation_scale = 0.0f;
            prepare_spectrum_prediction(frame, mode);
            /* Keep the ordinary quantizer when both coarse indices bypass prediction. */
            if (!original_predicted && frame->innovation_scale <= 0.0f)
                continue;
            packet_fine_target(frame, books, target);
            const float cutoff = entry.error;
            search_fine_codebook(books + 1, target, weights, &best, indices);
            if (entry.error < cutoff) {
                frame->second = entry.index[0];
                frame->base_error = entry.error;
                selected = *frame;
            }
        }
        *frame = selected;
    }
}
#endif

static void trace_packet_spectrum_prediction(const struct frame frames[FRAMES], enum Allocation mode, FILE *trace)
{
    for (int i = 1; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        struct prediction_input input;
        if (!packet_prediction_context(frame, &input, mode))
            continue;
        float row[2 + (PREDICTOR_TERMS + 2) * GRID] = {frame->voiced, input.distance};
        memcpy(row + 2, input.term, sizeof input.term);
        float storage[SHAPE_DIM];
        const float *coarse = coarse_codeword(shape_books(frame, mode), frame->first, storage);
        for (int k = 0; k < GRID; k++) {
            row[2 + 3 * GRID + k] = 1.25f * (frame->shape[k] - coarse[k]);
            row[2 + 4 * GRID + k] = frame->shape[GRID + k] - coarse[GRID + k];
        }
        if (fwrite(row, sizeof row[0], sizeof row / sizeof row[0], trace) != sizeof row / sizeof row[0])
            break;
    }
}

static void trace_predictive_innovations(const struct frame frames[FRAMES], enum Allocation mode, FILE *trace)
{
    for (int i = 1; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        if (frame->innovation_scale <= 0.0f)
            continue;
        const struct spectral_codebook *books = shape_books(frame, mode);
        float storage[SHAPE_DIM];
        const float *coarse = coarse_codeword(books, frame->first, storage);
        const float *selected = books[1].cb + SHAPE_DIM * frame->second;
        float row[2 + 2 * SHAPE_DIM] = {books[1].log2m, frame->refinement_group};
        for (int k = 0; k < SHAPE_DIM; k++) {
            row[2 + k] = (frame->shape[k] - coarse[k] - frame->spectrum_prediction[k]) / frame->innovation_scale;
            row[2 + SHAPE_DIM + k] = selected[k];
        }
        if (fwrite(row, sizeof row[0], sizeof row / sizeof row[0], trace) != sizeof row / sizeof row[0])
            break;
    }
}

#endif
