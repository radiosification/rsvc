/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef CODEC2_BLOCK_SYNTHESIS_H
#define CODEC2_BLOCK_SYNTHESIS_H

#include "../spectral/phase.h"

enum SpectrumInterpolation {
    SPECTRUM_LINEAR, SPECTRUM_POWER, SPECTRUM_CONSONANT, SPECTRUM_WARPED, SPECTRUM_RELEASE,
    SPECTRUM_MIXED_FIXED, SPECTRUM_MIXED_ADAPTIVE, SPECTRUM_MIXED_DENSE,
    SPECTRUM_MIXED_LIGHT, SPECTRUM_MIXED_UPPER, SPECTRUM_MIXED_EDGE,
    SPECTRUM_DISPERSED, SPECTRUM_PULSE_JITTER, SPECTRUM_MIXED_PITCH,
    SPECTRUM_FORMANT_ADAPTIVE, SPECTRUM_FORMANT_LOCAL, SPECTRUM_HARMONIC_BANDS, SPECTRUM_PHASE_GRID,
    SPECTRUM_EXACT_HARMONICS, SPECTRUM_EXACT_GRID, SPECTRUM_EXACT_FLOW,
    SPECTRUM_PHASE_GRID_EDGES, SPECTRUM_PHASE_GRID_HIGH, SPECTRUM_PHASE_GRID_BANDS,
    SPECTRUM_GAIN_QUARTERS, SPECTRUM_PHASE_GRID_BOUNDARIES, SPECTRUM_PHASE_GRID_CURVE,
    SPECTRUM_PHASE_GRID_NOISE_EDGES, SPECTRUM_PHASE_GRID_NOISE_BANDS,
    SPECTRUM_PHASE_GRID_PRESENCE, SPECTRUM_PHASE_GRID_CONSONANTS, SPECTRUM_PHASE_GRID_PREDICT,
    SPECTRUM_PHASE_GRID_PREDICT_SHAPE, SPECTRUM_PHASE_GRID_CONTINUOUS_SHORT,
    SPECTRUM_PHASE_GRID_CONTINUOUS_LONG, SPECTRUM_PHASE_GRID_CONTINUOUS_BALANCED,
    SPECTRUM_RECOVERY_GAIN, SPECTRUM_RECOVERY_GAIN_WIDE, SPECTRUM_RECOVERY_CONSONANTS,
    SPECTRUM_RECOVERY_TILT, SPECTRUM_RECOVERY_CONTRAST, SPECTRUM_RECOVERY_FLUX,
    SPECTRUM_RECOVERY_COMBINED, SPECTRUM_RECOVERY_ONSETS,
    SPECTRUM_GRID_PHASE_FRACTIONAL, SPECTRUM_GRID_PHASE_FRACTIONAL_BANDS, SPECTRUM_GRID_PHASE_STABLE
};

struct synthesis_history {
    uint32_t phase_state;
    float previous_wo;
    int has_middle;
    float middle_level;
    float middle[GRID];
    float receive_peak, receive_gain;
    int has_receive_peak;
    float grid_phase[NEWAMP1_PHASE_NFFT / 2 + 1];
};

static int receiver_profile(enum SpectrumInterpolation profile)
{
    return profile >= SPECTRUM_RECOVERY_GAIN && profile <= SPECTRUM_RECOVERY_ONSETS;
}

#if !defined(BLOCK_FIXED_GAIN_SEARCH) || defined(BLOCK_RECEIVER_TRIALS)
static int parse_receiver_profile(const char *name)
{
    static const char *const names[] = {
        "recovery-gain", "recovery-gain-wide", "recovery-consonants", "recovery-tilt",
        "recovery-contrast", "recovery-flux", "recovery-combined", "recovery-onsets",
        "phase-grid-fractional", "phase-grid-fractional-bands", "phase-grid-stable"
    };
    for (size_t i = 0; i < sizeof names / sizeof names[0]; i++)
        if (strcmp(name, names[i]) == 0)
            return SPECTRUM_RECOVERY_GAIN + (int)i;
    return -1;
}
#endif

static float receiver_gain(struct synthesis_history *history, enum SpectrumInterpolation profile,
                           float level, float nearby_peak, int voiced)
{
    const int all_speech = profile == SPECTRUM_RECOVERY_GAIN || profile == SPECTRUM_RECOVERY_GAIN_WIDE;
    if (!all_speech && profile != SPECTRUM_RECOVERY_CONSONANTS && profile != SPECTRUM_RECOVERY_COMBINED)
        return 0.0f;
    const float recent = history->has_receive_peak ? history->receive_peak - 0.26f : level;
    history->receive_peak = fmaxf(level, recent);
    history->has_receive_peak = 1;
    const float peak = fmaxf(history->receive_peak, nearby_peak - 2.0f);
    const float distance = peak - level;
    const float strength = profile == SPECTRUM_RECOVERY_GAIN_WIDE ? 0.40f : 0.24f;
    const float maximum = profile == SPECTRUM_RECOVERY_GAIN_WIDE ? 5.0f : 2.8f;
    const int active = all_speech || !voiced;
    const float gate = limit_spectrum((level - 5.0f) * 0.1f, 0.0f, 1.0f) *
                       limit_spectrum((38.0f - distance) * 0.1f, 0.0f, 1.0f);
    const float target = active ? gate * limit_spectrum(strength * (distance - 4.0f), 0.0f, maximum) : 0.0f;
    history->receive_gain += (target > history->receive_gain ? 0.65f : 0.44f) *
                             (target - history->receive_gain);
    return history->receive_gain;
}

static void recover_transient(float spectrum[GRID], const float left[GRID], const float right[GRID],
                              const float frequencies[GRID], enum SpectrumInterpolation profile,
                              int midpoint, int voiced, int transition)
{
    if (profile != SPECTRUM_RECOVERY_FLUX && profile != SPECTRUM_RECOVERY_ONSETS &&
        profile != SPECTRUM_RECOVERY_COMBINED)
        return;
    if (!midpoint || (voiced && (profile != SPECTRUM_RECOVERY_ONSETS || !transition)))
        return;
    for (int k = 0; k < GRID; k++) {
        const float band = limit_spectrum((frequencies[k] - 0.65f) * 0.62f, 0.0f, 1.0f);
        const float motion = right[k] - left[k];
        const float boost = profile == SPECTRUM_RECOVERY_ONSETS ?
            0.22f * fminf(12.0f, fmaxf(0.0f, motion - 3.0f)) :
            0.20f * fminf(12.0f, fmaxf(0.0f, fabsf(motion) - 3.0f));
        spectrum[k] += band * boost;
    }
}

#if defined(BLOCK_SUBFRAME_REFINEMENT) || defined(BLOCK_SUBFRAME_PREDICTOR)
static void add_subframe_correction(float spectrum[GRID], const float correction[SUBFRAME_BANDS], int shape_only)
{
    float sum = 0.0f;
    for (int k = 0; k < GRID; k++) {
        const int position = k > 2 ? k - 2 : 0;
        const int band = position / 5;
        const float delta = band >= SUBFRAME_BANDS - 1 ? correction[SUBFRAME_BANDS - 1] :
            correction[band] + 0.2f * (position % 5) * (correction[band + 1] - correction[band]);
        spectrum[k] += delta;
        sum += delta;
    }
    if (shape_only)
        for (int k = 0; k < GRID; k++)
            spectrum[k] -= sum / GRID;
}
#endif

static void emphasise_speech_band(float spectrum[GRID], const float frequencies[GRID],
                                   enum SpectrumInterpolation profile, int voiced, float level)
{
    const int presence = profile == SPECTRUM_PHASE_GRID_PRESENCE;
    const float amount = presence ? 1.0f : voiced ? 0.0f : limit_spectrum((level - 4.0f) / 18.0f, 0.0f, 1.0f);
    if (amount == 0.0f)
        return;
    for (int k = 0; k < GRID; k++) {
        const float f = frequencies[k];
        const float high = presence ? limit_spectrum(fminf((f - 0.65f) / 0.85f, (3.75f - f) / 0.9f), 0.0f, 1.0f)
                                    : limit_spectrum((f - 0.9f) / 1.2f, 0.0f, 1.0f);
        const float low = limit_spectrum((0.55f - f) / 0.4f, 0.0f, 1.0f);
        spectrum[k] += amount * (presence ? 1.2f * high - 2.2f * low : 2.0f * high - 1.0f * low);
    }
}

static void rescale_harmonics(MODEL *model, const float adjusted[MAX_AMP + 1])
{
    float before = 0.0f, after = 0.0f;
    for (int h = 1; h <= model->L; h++) {
        before += model->A[h] * model->A[h];
        after += adjusted[h] * adjusted[h];
    }
    const float scale = sqrtf(before / after);
    for (int h = 1; h <= model->L; h++)
        model->A[h] = scale * adjusted[h];
}

static void recover_harmonics(MODEL *model, const float spectrum[GRID], float spacing,
                             enum SpectrumInterpolation profile)
{
    const int contrast = profile == SPECTRUM_RECOVERY_CONTRAST;
    const int tilt = profile == SPECTRUM_RECOVERY_TILT ||
                     (!model->voiced && (profile == SPECTRUM_RECOVERY_CONSONANTS ||
                                         profile == SPECTRUM_RECOVERY_COMBINED));
    if ((!contrast || !model->voiced) && !tilt)
        return;
    float adjusted[MAX_AMP + 1];
    const int radius = (int)fmaxf(1.0f, roundf(0.48f / spacing));
    const float high_minus_low = 0.25f * (spectrum[21] + spectrum[23] + spectrum[25] + spectrum[27] -
                                         spectrum[5] - spectrum[7] - spectrum[9] - spectrum[11]);
    const float amount = profile == SPECTRUM_RECOVERY_TILT ? 0.30f :
                         0.28f * limit_spectrum((high_minus_low + 23.0f) / 24.0f, 0.0f, 1.0f);
    for (int h = 1; h <= model->L; h++) {
        float multiplier = 1.0f;
        if (tilt) {
            const float frequency = h * spacing;
            multiplier += amount * limit_spectrum((frequency - 0.7f) / 2.0f, 0.0f, 1.0f);
        }
        if (contrast && h > radius && h + radius <= model->L) {
            const float center = model->A[h];
            const float shoulders = 0.5f * (model->A[h - radius] + model->A[h + radius]);
            multiplier += 0.24f * (center - shoulders) / (center + shoulders + 0.001f);
        }
        adjusted[h] = model->A[h] * multiplier;
    }
    rescale_harmonics(model, adjusted);
}

static void formant_contrast(MODEL *model, float spacing)
{
    float adjusted[MAX_AMP + 1];
    const int radius = (int)fmaxf(1.0f, roundf(0.45f / spacing));
    for (int h = 1; h <= model->L; h++) {
        const int left = h - radius, right = h + radius;
        if (left < 1 || right > model->L) {
            adjusted[h] = model->A[h];
        } else {
            const float peak = model->A[h] / sqrtf(model->A[left] * model->A[right]);
            const float boost = limit_spectrum(5.0f * log10f(peak), -3.0f, 3.0f);
            adjusted[h] = model->A[h] * POW10F(boost / 20.0f);
        }
    }
    rescale_harmonics(model, adjusted);
}

static void terminated_envelope(const float spectrum[GRID], const float frequencies[GRID],
                                float magnitudes[GRID + 2], float knots[GRID + 2])
{
    magnitudes[0] = magnitudes[GRID + 1] = 0.0f;
    knots[0] = 0.0f;
    knots[GRID + 1] = 4.0f;
    memcpy(magnitudes + 1, spectrum, GRID * sizeof(float));
    memcpy(knots + 1, frequencies, GRID * sizeof(float));
}

static void integrate_harmonics(MODEL *model, float spacing, const float spectrum[GRID],
                                const float frequencies[GRID])
{
    float magnitudes[GRID + 2], knots[GRID + 2];
    float sample[2 * MAX_AMP], db[2 * MAX_AMP], adjusted[MAX_AMP + 1];
    terminated_envelope(spectrum, frequencies, magnitudes, knots);
    for (int h = 0; h < model->L; h++) {
        sample[2 * h] = (h + 0.67f) * spacing;
        sample[2 * h + 1] = fminf(4.0f, (h + 1.33f) * spacing);
    }
    rsvc_spectral_interp_para(db, knots, magnitudes, GRID + 2, sample, 2 * model->L);
    for (int h = 1; h <= model->L; h++) {
        const float center = model->A[h] * model->A[h];
        const float left = POW10F(db[2 * h - 2] / 10.0f);
        const float right = POW10F(db[2 * h - 1] / 10.0f);
        adjusted[h] = sqrtf(0.5f * center + 0.25f * (left + right));
    }
    rescale_harmonics(model, adjusted);
}

/* Below the first spectral grid point (200 Hz), interpolation towards
 * the DC endpoint can attenuate H1. Predict its amplitude relative to
 * the mean of H2 through H8 using four trained ReLU units. */
static void restore_fundamental(MODEL *model, float pitch_khz)
{
    enum { first = 2, last = 8, harmonics = last - first + 1, units = 4 };
    const float cutoff_khz = 0.200f;
    const float taper_khz = 0.060f;
    if (!model->voiced || pitch_khz >= cutoff_khz || model->L < last)
        return;

    /* Folding the normalisation into the weights lets us use linear
     * amplitudes directly. The final input is pitch in Hz times their sum. */
    static const float weights[units][harmonics + 1] = {
        {0.611452562f, -0.194924618f, 0.069740951f, -0.350070162f,
         0.218230031f, -0.0896875065f, 0.127322088f, 0.000657901586f},
        {0.253051943f, -1.64413553f, -0.0069115898f, -0.733886183f,
         0.30803618f, -0.695596913f, -0.150951165f, 0.0020520351f},
        {0.631185767f, 0.618295553f, 0.817037106f, 0.644495208f,
         0.382854527f, 0.829184912f, 0.441870713f, -0.00615575425f},
        {0.297803818f, -0.202034132f, 0.0235893762f, 0.159127567f,
         0.0604673618f, -0.31897547f, 0.16554081f, 0.000199938441f}
    };
    float sum = 0.0f;
    for (int h = first; h <= last; ++h)
        sum += model->A[h];

    const float pitch_input = pitch_khz * 1000.0f * sum;
    float estimate = 0.0f;
    for (int j = 0; j < units; ++j) {
        float value = weights[j][harmonics] * pitch_input;
        for (int h = first; h <= last; ++h)
            value += weights[j][h - first] * model->A[h];
        estimate += fmaxf(0.0f, value);
    }

    /* Only raise H1, up to 4x amplitude. Fade the boost out from 140 to 200 Hz. */
    const float original = model->A[1];
    const float boost = fminf(3.0f * original, fmaxf(0.0f, estimate - original));
    const float mix = fminf(1.0f, (cutoff_khz - pitch_khz) * (1.0f / taper_khz));
    model->A[1] += mix * boost;
}

static int grid_phase_fractional(enum SpectrumInterpolation profile)
{
    return profile >= SPECTRUM_GRID_PHASE_FRACTIONAL && profile <= SPECTRUM_GRID_PHASE_STABLE;
}

static void rate_k_phase(rsvc_spectral_core *c2, COMP phase[MAX_AMP + 1], const MODEL *model,
                         const float spectrum[GRID], enum SpectrumInterpolation profile,
                         struct synthesis_history *history)
{
    const int size = NEWAMP1_PHASE_NFFT, bins = size / 2 + 1;
    float magnitudes[GRID + 2], knots[GRID + 2];
    float sample[bins], db[bins], angles[bins];
    terminated_envelope(spectrum, c2->rate_K_sample_freqs_kHz, magnitudes, knots);
    if (profile == SPECTRUM_PHASE_GRID_EDGES) {
        magnitudes[0] = spectrum[0];
        magnitudes[GRID + 1] = spectrum[GRID - 1];
    }
    for (int bin = 0; bin < bins; bin++)
        sample[bin] = 8.0f * bin / size;
    rsvc_spectral_interp_para(db, knots, magnitudes, GRID + 2, sample, bins);
    rsvc_spectral_mag_to_phase(angles, db, size, c2->phase_fft_fwd_cfg, c2->phase_fft_inv_cfg);
    if (profile == SPECTRUM_GRID_PHASE_STABLE) {
        if (history->previous_wo > 0.0f && fabsf(model->Wo - history->previous_wo) <= 0.15f * model->Wo)
            for (int i = 0; i < bins; i++)
                angles[i] += 0.30f * (history->grid_phase[i] - angles[i]);
        memcpy(history->grid_phase, angles, sizeof angles);
    }
    /* The full envelope determines the lower phases. Synthesis assigns
     * random phases directly from the periodic cutoff upwards. */
    for (int h = 1; h <= model->L && h * model->Wo < c2->periodic_limit; h++) {
        const double position = h * model->Wo * size / TWO_PI;
        float angle;
        if (grid_phase_fractional(profile)) {
            const int low = (int)fmin(position, bins - 1);
            const int high = low < bins - 1 ? low + 1 : low;
            angle = angles[low] + (float)(position - low) * (angles[high] - angles[low]);
        } else {
            angle = angles[(int)(0.5f + position)];
        }
        phase[h] = (COMP){cosf(angle), sinf(angle)};
    }
}

static void adjust_voiced_phase(COMP phase[MAX_AMP + 1], const MODEL *model,
                                enum SpectrumInterpolation profile, int transition, uint32_t *state)
{
    if (!model->voiced || (profile != SPECTRUM_DISPERSED && profile != SPECTRUM_PULSE_JITTER))
        return;
    const int jittered = profile == SPECTRUM_PULSE_JITTER;
    if (jittered && !transition)
        return;

    float shift = 0.0f;
    if (jittered) {
        uint32_t value = *state;
        value ^= value << 13;
        value ^= value >> 17;
        value ^= value << 5;
        *state = value;
        shift = 2.0f * ((int)(value & 255) - 128) / 128.0f;
    }
    for (int h = 1; h <= model->L; h++) {
        const float radians = h * model->Wo;
        const float frequency = radians / PI;
        const float angle = jittered ? shift * radians * fminf(1.0f, 1.5f * frequency)
                                     : radians * (3.0f - 5.0f * frequency);
        const float cosine = cosf(angle), sine = sinf(angle);
        const COMP previous = phase[h];
        phase[h].real = previous.real * cosine - previous.imag * sine;
        phase[h].imag = previous.imag * cosine + previous.real * sine;
    }
}

#ifdef BLOCK_MIXED_EXCITATION
void gain32_set_mixed_excitation(float fraction, int upper_only, int dense_unvoiced);
void gain32_set_exact_oscillators(int enabled);
void gain32_set_continuous_noise(int variant);

static float excitation_fraction(enum Allocation mode, int code, int hop)
{
    if (code < 0)
        return 0.0f;
    if (mode == COARSE_EXCITATION_LEVEL)
        return 0.28f * code;
    const float early = (code & 2) ? 0.72f : 0.0f;
    const float late = (code & 1) ? 0.72f : 0.0f;
    return hop < 2 ? early : hop == 2 ? 0.5f * (early + late) : late;
}

static void set_block_excitation(enum SpectrumInterpolation profile, const float shape[GRID],
                                 const float frequencies[GRID], int transition, int hop, float pitch_hz)
{
    float fraction = 0.0f;
    const int edges = profile == SPECTRUM_MIXED_EDGE || profile == SPECTRUM_PHASE_GRID_NOISE_EDGES;
    const int noise_bands = profile == SPECTRUM_PHASE_GRID_NOISE_BANDS;
    if (profile == SPECTRUM_MIXED_FIXED || profile == SPECTRUM_MIXED_UPPER) {
        fraction = 0.50f;
    } else if (profile == SPECTRUM_MIXED_LIGHT) {
        fraction = 0.12f;
    } else if (profile == SPECTRUM_MIXED_ADAPTIVE || profile == SPECTRUM_MIXED_DENSE ||
               profile == SPECTRUM_MIXED_PITCH || noise_bands || (edges && transition)) {
        float lower = 0.0f, upper = 0.0f;
        float upper_peak = -INFINITY;
        int mid_count = 0, high_count = 0;
        for (int k = 0; k < GRID; k++) {
            if (frequencies[k] >= 2.35f && frequencies[k] <= 3.65f) {
                upper += shape[k];
                upper_peak = fmaxf(upper_peak, shape[k]);
                high_count++;
            } else if (frequencies[k] >= 0.65f && frequencies[k] <= 1.65f) {
                lower += shape[k];
                mid_count++;
            }
        }
        if (mid_count && high_count) {
            const float high_mean = upper / high_count;
            const float tilt = high_mean - lower / mid_count;
            const float evidence = fminf(1.0f, fmaxf(0.0f, (tilt + 23.0f) / 18.0f));
            if (noise_bands) {
                const float flatness = limit_spectrum((10.0f - (upper_peak - high_mean)) / 8.0f, 0.0f, 1.0f);
                fraction = (transition ? 0.62f : 0.42f) * flatness * evidence;
            } else if (edges) {
                const int nearest = transition < 0 ? 1 : 2;
                fraction = (hop == nearest ? 0.75f : 0.28f) * evidence;
            } else {
                fraction = transition ? 0.25f + 0.55f * evidence : 0.35f * evidence;
            }
        }
    }
    if (profile == SPECTRUM_MIXED_PITCH)
        fraction *= fminf(1.0f, fmaxf(0.0f, (pitch_hz - 145.0f) / 60.0f));
    const int upper_only = profile == SPECTRUM_MIXED_UPPER || edges || noise_bands;
    gain32_set_mixed_excitation(fraction, upper_only, profile == SPECTRUM_MIXED_DENSE);
    if (profile >= SPECTRUM_PHASE_GRID_CONTINUOUS_SHORT && profile <= SPECTRUM_PHASE_GRID_CONTINUOUS_BALANCED)
        gain32_set_continuous_noise(profile - SPECTRUM_PHASE_GRID_CONTINUOUS_SHORT);
}
#endif

static float spectral_power_midpoint(float left, float right)
{
    return fmaxf(left, right) - 3.0103f +
           4.342945f * log1pf(expf(-0.2302585f * fabsf(left - right)));
}

#ifdef BLOCK_TRAINED_QUARTERS
#include "block_quarter_tables.h"
#endif

static int quarter_bits(enum Allocation mode)
{
    return mode == COARSE_QUARTER_WIDE ? 3 : 2;
}

static float quarter_correction(enum Allocation mode, int voiced, int code, int bin)
{
#ifdef BLOCK_TRAINED_QUARTERS
    const float *table = quarter_correction_tables[quarter_bits(mode) - 2][voiced];
    return table[code * GRID + bin];
#else
    (void)mode;
    (void)voiced;
    (void)code;
    (void)bin;
    return 0.0f;
#endif
}

static float quarter_spectrum(float left, float right, float frequency, enum Allocation mode, int code)
{
    const float linear = 0.5f * (left + right);
    if (!code)
        return linear;
    if (mode == COARSE_QUARTER_TIME) {
        if (code == 3)
            return spectral_power_midpoint(left, right);
        return left + (code == 1 ? 0.15f : 0.85f) * (right - left);
    }
    const float band = fminf(1.0f, fmaxf(0.0f, (frequency - 0.8f) / 2.2f));
    if (code == 3)
        return linear + 4.5f;
    const float tilt = 7.0f * band - 2.0f;
    return linear + (code == 1 ? tilt : -tilt);
}

static void retimed_shape_weights(int hop, int code, float weights[3])
{
    const int midpoint = code == 1 ? 1 : code == 2 ? 3 : 2;
    if (hop < midpoint) {
        weights[1] = (float)hop / midpoint;
        weights[0] = 1.0f - weights[1];
        weights[2] = 0.0f;
    } else {
        weights[2] = (float)(hop - midpoint) / (HOPS - midpoint);
        weights[1] = 1.0f - weights[2];
        weights[0] = 0.0f;
    }
}

static float sample_envelope(const float spectrum[GRID], float bin)
{
    if (bin <= 0.0f)
        return spectrum[0];
    if (bin >= GRID - 1)
        return spectrum[GRID - 1];
    const int low = (int)bin;
    const float fraction = bin - low;
    return spectrum[low] + fraction * (spectrum[low + 1] - spectrum[low]);
}

/* Compare spectral slopes to separate movement along frequency from gain. */
static int envelope_shift(const float left[GRID], const float right[GRID], int start, int end)
{
    float mismatch[5] = {0};
    float contrast = 0.0f;
    for (int k = start; k < end; k++) {
        const float slope = left[k + 1] - left[k - 1];
        contrast += slope * slope;
        for (int shift = -2; shift <= 2; shift++) {
            const int bin = k + shift;
            const float difference = slope - (right[bin + 1] - right[bin - 1]);
            mismatch[shift + 2] += difference * difference;
        }
    }
    if (contrast < 10.0f * (end - start))
        return 0;
    float best = 0.8f * mismatch[2];
    int movement = 0;
    for (int shift = -2; shift <= 2; shift++) {
        const float cost = mismatch[shift + 2] + 0.04f * abs(shift) * contrast;
        if (shift && cost < best) {
            best = cost;
            movement = shift;
        }
    }
    return movement;
}

static void spectrum_midpoint(float midpoint[GRID], const float left[GRID], const float right[GRID],
                              const float frequency[GRID], enum SpectrumInterpolation profile,
                              int voiced_pair)
{
    int low_shift = 0, high_shift = 0;
    if (profile == SPECTRUM_WARPED && voiced_pair) {
        low_shift = envelope_shift(left, right, 3, 14);
        high_shift = envelope_shift(left, right, 14, GRID - 3);
    }
    for (int k = 0; k < GRID; k++) {
        const float linear = 0.5f * (left[k] + right[k]);
        if (profile == SPECTRUM_POWER) {
            midpoint[k] = spectral_power_midpoint(left[k], right[k]);
        } else if (profile == SPECTRUM_CONSONANT && !voiced_pair) {
            const float emphasis = fminf(1.0f, fmaxf(0.0f, (frequency[k] - 0.9f) / 1.7f));
            midpoint[k] = linear + 0.65f * emphasis * (spectral_power_midpoint(left[k], right[k]) - linear);
        } else if (low_shift || high_shift) {
            const float blend = fminf(1.0f, fmaxf(0.0f, (k - 10.0f) / 8.0f));
            const float edge = fminf(1.0f, fminf(k, GRID - 1 - k) / 3.0f);
            const float half_shift = 0.5f * edge * ((1.0f - blend) * low_shift + blend * high_shift);
            const float moved = 0.5f * (sample_envelope(left, k - half_shift) +
                                         sample_envelope(right, k + half_shift));
            midpoint[k] = 0.2f * linear + 0.8f * moved;
        } else {
            midpoint[k] = linear;
        }
    }
}

#endif
