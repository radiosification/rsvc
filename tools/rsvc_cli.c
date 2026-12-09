/* SPDX-License-Identifier: GPL-3.0-or-later */

#include <stdio.h>
#include <string.h>

#include "rsvc.h"

static void read_pcm(int16_t *pcm, const uint8_t *bytes, unsigned samples)
{
    for (unsigned i = 0; i < samples; ++i) {
        const unsigned sample = bytes[2 * i] | (unsigned)bytes[2 * i + 1] << 8;
        pcm[i] = sample <= INT16_MAX ? (int16_t)sample : (int16_t)((int32_t)sample - 65536);
    }
}

static void write_pcm(uint8_t *bytes, const int16_t *pcm, unsigned samples)
{
    for (unsigned i = 0; i < samples; ++i) {
        const uint16_t sample = (uint16_t)pcm[i];
        bytes[2 * i] = (uint8_t)sample;
        bytes[2 * i + 1] = (uint8_t)(sample >> 8);
    }
}

#define ALWAYS_OK(call) ((void)(call), true)
#define CHECK_STATUS(call) (call)
#define KEEP_STATE(rate, encode, encoder, decoder) ((void)0)
#define FREE_STATE(rate, encode, encoder, decoder)                                             \
    ((encode) ? rsvc##rate##_encoder_destroy(encoder) : rsvc##rate##_decoder_destroy(decoder))

#define DEFINE_STREAM(rate, INIT, DECODE, CLEANUP)                                              \
    static int stream_##rate(bool encode)                                                      \
    {                                                                                          \
        rsvc##rate##_encoder encoder;                                                          \
        rsvc##rate##_decoder decoder;                                                          \
        const bool ready = encode ? INIT(rsvc##rate##_encoder_init(&encoder))                    \
                                  : INIT(rsvc##rate##_decoder_init(&decoder));                  \
        if (!ready) {                                                                          \
            fputs("Could not initialize codec\n", stderr);                                      \
            return 1;                                                                          \
        }                                                                                      \
        int16_t pcm[RSVC##rate##_SAMPLES];                                                       \
        uint8_t bytes[2 * RSVC##rate##_SAMPLES];                                                \
        uint8_t packet[RSVC##rate##_BYTES];                                                      \
        const size_t in_size = encode ? sizeof bytes : sizeof packet;                           \
        size_t got = 0;                                                                        \
        bool ok = true;                                                                        \
        while (ok && (got = fread(encode ? bytes : packet, 1, in_size, stdin)) == in_size) {     \
            if (encode) {                                                                      \
                read_pcm(pcm, bytes, RSVC##rate##_SAMPLES);                                     \
                rsvc##rate##_encode(&encoder, packet, pcm);                                     \
                ok = fwrite(packet, sizeof packet, 1, stdout) == 1;                            \
            } else {                                                                           \
                if (!DECODE(rsvc##rate##_decode(&decoder, pcm, packet))) {                       \
                    fputs("Invalid codec packet\n", stderr);                                    \
                    ok = false;                                                                \
                    break;                                                                     \
                }                                                                              \
                write_pcm(bytes, pcm, RSVC##rate##_SAMPLES);                                    \
                ok = fwrite(bytes, sizeof bytes, 1, stdout) == 1;                              \
            }                                                                                  \
        }                                                                                      \
        CLEANUP(rate, encode, &encoder, &decoder);                                              \
        if (ok && got != 0)                                                                    \
            fputs("Input ended in a partial frame\n", stderr);                                 \
        return !ok || got != 0 || ferror(stdin) || fflush(stdout) != 0;                         \
    }

#if !defined(RSVC_RATE) || RSVC_RATE == 3200
DEFINE_STREAM(3200, ALWAYS_OK, ALWAYS_OK, KEEP_STATE)
#endif
#if !defined(RSVC_RATE) || RSVC_RATE == 2400
DEFINE_STREAM(2400, ALWAYS_OK, ALWAYS_OK, KEEP_STATE)
#endif
#if !defined(RSVC_RATE) || RSVC_RATE == 1200
DEFINE_STREAM(1200, ALWAYS_OK, ALWAYS_OK, KEEP_STATE)
#endif
#if !defined(RSVC_RATE) || RSVC_RATE == 600
DEFINE_STREAM(600, CHECK_STATUS, CHECK_STATUS, FREE_STATE)
#endif

static const struct {
    const char *rate;
    int (*stream)(bool encode);
} modes[] = {
#if !defined(RSVC_RATE) || RSVC_RATE == 3200
    {"3200", stream_3200},
#endif
#if !defined(RSVC_RATE) || RSVC_RATE == 2400
    {"2400", stream_2400},
#endif
#if !defined(RSVC_RATE) || RSVC_RATE == 1200
    {"1200", stream_1200},
#endif
#if !defined(RSVC_RATE) || RSVC_RATE == 600
    {"600", stream_600},
#endif
};

int main(int argc, char **argv)
{
    const size_t mode_count = sizeof modes / sizeof modes[0];
    if (argc == 3 && (!strcmp(argv[2], "encode") || !strcmp(argv[2], "decode"))) {
        const bool encode = !strcmp(argv[2], "encode");
        for (size_t i = 0; i < mode_count; ++i)
            if (!strcmp(argv[1], modes[i].rate))
                return modes[i].stream(encode);
    }

    fputs("Usage: rsvc {", stderr);
    for (size_t i = 0; i < mode_count; ++i)
        fprintf(stderr, "%s%s", i ? "|" : "", modes[i].rate);
    fputs("} {encode|decode} < input > output\n"
          "PCM is mono signed 16-bit little-endian at 8000 Hz.\n", stderr);
    return 2;
}
