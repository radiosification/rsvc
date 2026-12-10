/* SPDX-License-Identifier: GPL-3.0-only */

/* Decision thresholds fitted on transitions from training speakers. */

static float probability_onset_1(const float x[12])
{
    if (x[1] <= 5.2832947f) {
        if (x[2] <= 24.3048153f) {
            if (x[3] <= 13.4576058f) {
                return 0.182846f;
            }
            return 0.411632f;
        }
        if (x[6] <= 14.8941383f) {
            return 0.588497f;
        }
        return 0.247185f;
    }
    if (x[9] <= 1.5529909f) {
        if (x[6] <= 11.1618900f) {
            return 0.285391f;
        }
        return 0.104821f;
    }
    if (x[5] <= -13.6350002f) {
        return 0.186585f;
    }
    return 0.055019f;
}

static float probability_onset_2(const float x[12])
{
    if (x[2] <= 28.3824234f) {
        if (x[3] <= 13.6698685f) {
            if (x[9] <= 11.6619701f) {
                return 0.251330f;
            }
            return 0.056709f;
        }
        if (x[2] <= 13.7764506f) {
            return 0.357905f;
        }
        return 0.633231f;
    }
    if (x[9] <= 4.8578777f) {
        if (x[1] <= 4.6575756f) {
            return 0.837182f;
        }
        return 0.634758f;
    }
    if (x[9] <= 15.0888653f) {
        return 0.355872f;
    }
    return 0.066425f;
}

static float probability_release_1(const float x[12])
{
    if (x[3] <= 8.1923103f) {
        if (x[2] <= 26.5623579f) {
            if (x[9] <= -11.4314494f) {
                return 0.650970f;
            }
            return 0.405522f;
        }
        if (x[3] <= -3.0848732f) {
            return 0.441713f;
        }
        return 0.772139f;
    }
    if (x[2] <= 12.0804019f) {
        if (x[4] <= -4.2103975f) {
            return 0.729280f;
        }
        return 0.517787f;
    }
    if (x[2] <= 26.9159937f) {
        return 0.813973f;
    }
    return 0.911447f;
}

static float probability_release_2(const float x[12])
{
    if (x[3] <= 9.1174426f) {
        if (x[2] <= 33.3992214f) {
            if (x[3] <= -0.0833926f) {
                return 0.141217f;
            }
            return 0.317094f;
        }
        if (x[6] <= -12.5219016f) {
            return 0.253659f;
        }
        return 0.724227f;
    }
    if (x[2] <= 12.3137856f) {
        if (x[4] <= -4.4714661f) {
            return 0.555150f;
        }
        return 0.359994f;
    }
    if (x[2] <= 26.2101984f) {
        return 0.674683f;
    }
    return 0.819569f;
}
