/* SPDX-License-Identifier: GPL-3.0-only */
#pragma once

/* Only the unused tail of comfort-noise packets carries residuals.
 * Both ends use the same gain ordering. Ties stay in time order. */
static int spectral_order(const struct frame *frames, int order[FRAMES])
{
    int count = 0, peaks[FRAMES];
    for (int i = 0; i < FRAMES; i++) {
        if (skips_spectrum(frames + i))
            continue;
        const int *g = block_gain_db10[frames[i].voiced][frames[i].gain];
        peaks[i] = g[0] > g[1] ? g[0] : g[1];
        int j = count++;
        while (j > 0 && peaks[order[j - 1]] < peaks[i]) {
            order[j] = order[j - 1];
            j--;
        }
        order[j] = i;
    }
    return count == FRAMES ? 0 : count;
}

/* cos(pi * i / (2 * GRID)), reflected to construct the non-DC DCT
 * basis without storing a full matrix or evaluating cosines at run time. */
_Static_assert(GRID == 29, "Update the spectral refinement basis for this grid");
static const float spectral_cosine[GRID + 1] = {
    1.0000000000f, 0.9985334139f, 0.9941379572f, 0.9868265225f, 0.9766205557f,
    0.9635499925f, 0.9476531712f, 0.9289767198f, 0.9075754197f, 0.8835120444f,
    0.8568571762f, 0.8276889982f, 0.7960930657f, 0.7621620551f, 0.7259954919f,
    0.6876994589f, 0.6473862848f, 0.6051742152f, 0.5611870654f, 0.5155538572f,
    0.4684084407f, 0.4198891016f, 0.3701381553f, 0.3193015301f, 0.2675283385f,
    0.2149704402f, 0.1617819966f, 0.1081190184f, 0.0541389086f, 0.0000000000f,
};

/* Code zero leaves the envelope unchanged. Each non-DC component can
 * move both anchors together or apart, with two signs and two magnitudes.
 * Short fields select the lowest common components first. */
enum { SPECTRAL_CODES = 8 * (GRID - 1) };

static void spectral_step(float delta[SHAPE_DIM], int code, int stage)
{
    const int pair = (code - 1) / 2;
    const int axis = pair % (2 * (GRID - 1));
    const int motion = axis % 4 >= 2;
    const int component = (axis / 4) * 2 + axis % 2 + 1;
    float amplitude = pair < 2 * (GRID - 1) ? 1.5f : 3.5f;
    if (stage >= 2)
        amplitude *= 0.75f;
    if (stage >= 4)
        amplitude *= 0.75f;
    if (!(code & 1))
        amplitude = -amplitude;
    for (int k = 0; k < GRID; k++) {
        int phase = (component * (2 * k + 1)) % (4 * GRID);
        if (phase > 2 * GRID)
            phase = 4 * GRID - phase;
        const float basis = phase > GRID ? -spectral_cosine[2 * GRID - phase] : spectral_cosine[phase];
        const float value = amplitude * basis;
        delta[k] = 0.8f * value;  /* Undo the midpoint's 1.25 reconstruction scale. */
        delta[k + GRID] = motion ? -value : value;
    }
}

static float spectral_error(const float *residual, const float *delta, float metric[3][GRID])
{
    float sum = 0.0f;
    for (int k = 0; k < GRID; k++) {
        const float middle = 1.25f * (residual[k] - delta[k]);
        const float end = residual[k + GRID] - delta[k + GRID];
        const float motion = end - middle;
        sum += metric[0][k] * middle * middle + metric[1][k] * end * end + metric[2][k] * motion * motion;
    }
    return sum;
}

/* Split the last 9 to 12 bits evenly to avoid a very short final stage. */
static int spectral_stage_width(int left)
{
    if (left <= 8)
        return left;
    return left <= 12 ? (left + 1) / 2 : 8;
}

static void encode_spectral_tail(const struct frame frames[FRAMES], enum Allocation mode,
                                 const int widths[FRAMES], const float *frequencies,
                                 const float *weights, unsigned char *bits, unsigned *position)
{
    if (*position >= BLOCK_BITS)
        return;
    int order[FRAMES];
    const int count = spectral_order(frames, order);
    if (!count)
        return;

    /* Stages rotate through frames in gain order. Record their bit positions
     * so the encoder only needs one frame's residual and weights at a time. */
    unsigned offsets[BLOCK_BYTES + 1];
    int stages = 0;
    while (*position < BLOCK_BITS) {
        offsets[stages++] = *position;
        *position += spectral_stage_width(BLOCK_BITS - *position);
    }
    offsets[stages] = *position;

    for (int i = 0; i < count && i < stages; i++) {
        const int j = order[i];
        const struct frame *frame = frames + j;
        float target[2 + SHAPE_DIM], metric[3][GRID];
        joint_residual(frame, mode, target);
        float *residual = target + 2;
        if (widths[j]) {
            const float *shift = joint_vector_book(frame, mode, widths[j]) +
                                 joint_vector_dimensions(mode) * frame->refinement + 2;
            for (int k = 0; k < SHAPE_DIM; k++)
                residual[k] -= shift[k];
        }
        learned_fine_weights(frame, frequencies, weights, metric);
        for (int n = i; n < stages; n += count) {
            unsigned offset = offsets[n];
            const int width = offsets[n + 1] - offset;
            float delta[SHAPE_DIM] = {0};
            int best = 0;
            float least = spectral_error(residual, delta, metric);
            for (int code = 1; code < (1 << width) && code <= SPECTRAL_CODES; code++) {
                spectral_step(delta, code, n / count);
                const float error = spectral_error(residual, delta, metric);
                if (error < least) {
                    least = error;
                    best = code;
                }
            }
            rsvc_pack_binary(bits, &offset, best, width);
            if (best && n + count < stages) {
                spectral_step(delta, best, n / count);
                for (int k = 0; k < SHAPE_DIM; k++)
                    residual[k] -= delta[k];
            }
        }
    }
}

static int decode_spectral_tail(struct frame frames[FRAMES], const unsigned char *bits, unsigned *position)
{
    if (*position >= BLOCK_BITS)
        return 1;
    int order[FRAMES];
    const int count = spectral_order(frames, order);
    if (!count)
        return 1;
    for (int n = 0; *position < BLOCK_BITS; n++) {
        const int width = spectral_stage_width(BLOCK_BITS - *position);
        const int code = read_field(bits, position, width);
        if (code < 0 || code > SPECTRAL_CODES)
            return 0;
        if (code) {
            struct frame *frame = frames + order[n % count];
            float delta[SHAPE_DIM];
            spectral_step(delta, code, n / count);
            for (int k = 0; k < SHAPE_DIM; k++)
                frame->spectral_delta[k] += delta[k];
            frame->has_spectral_delta = true;
        }
    }
    return 1;
}
