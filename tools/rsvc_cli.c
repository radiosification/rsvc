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

#define DEFINE_STREAM(rate)                                                                    \
    static int stream_##rate(bool encode)                                                      \
    {                                                                                          \
        rsvc##rate##_encoder encoder;                                                          \
        rsvc##rate##_decoder decoder;                                                          \
        if (encode)                                                                            \
            rsvc##rate##_encoder_init(&encoder);                                                \
        else                                                                                   \
            rsvc##rate##_decoder_init(&decoder);                                                \
        int16_t pcm[RSVC##rate##_SAMPLES];                                                       \
        uint8_t bytes[2 * RSVC##rate##_SAMPLES];                                                \
        uint8_t packet[RSVC##rate##_BYTES];                                                      \
        const size_t in_size = encode ? sizeof bytes : sizeof packet;                           \
        size_t got;                                                                            \
        while ((got = fread(encode ? bytes : packet, 1, in_size, stdin)) == in_size) {           \
            if (encode) {                                                                      \
                read_pcm(pcm, bytes, RSVC##rate##_SAMPLES);                                     \
                rsvc##rate##_encode(&encoder, packet, pcm);                                     \
                if (fwrite(packet, sizeof packet, 1, stdout) != 1)                              \
                    return 1;                                                                  \
            } else {                                                                           \
                rsvc##rate##_decode(&decoder, pcm, packet);                                     \
                write_pcm(bytes, pcm, RSVC##rate##_SAMPLES);                                    \
                if (fwrite(bytes, sizeof bytes, 1, stdout) != 1)                                \
                    return 1;                                                                  \
            }                                                                                  \
        }                                                                                      \
        if (got != 0)                                                                          \
            fputs("Input ended in a partial frame\n", stderr);                                 \
        return got != 0 || ferror(stdin) || fflush(stdout) != 0;                                \
    }

DEFINE_STREAM(2400)

int main(int argc, char **argv)
{
    if (argc == 3 && (!strcmp(argv[2], "encode") || !strcmp(argv[2], "decode"))) {
        const bool encode = !strcmp(argv[2], "encode");
        if (!strcmp(argv[1], "2400"))
            return stream_2400(encode);
    }

    fputs("Usage: rsvc 2400 {encode|decode} < input > output\n"
          "PCM is mono signed 16-bit little-endian at 8000 Hz.\n", stderr);
    return 2;
}
