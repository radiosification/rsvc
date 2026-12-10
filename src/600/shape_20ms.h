/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef SHAPE_20MS_H
#define SHAPE_20MS_H

static inline float newamp1_remove_shape_level(const float spectrum[], float shape[], int size)
{
    float sum = 0.0f;
    for (int k = 0; k < size; k++)
        sum += spectrum[k];
    float level = sum / size;
    for (int k = 0; k < size; k++)
        shape[k] = spectrum[k] - level;
    return level;
}

#endif
