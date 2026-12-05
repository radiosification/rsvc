# RSVC

RSVC is a fixed-point speech codec for mono 8 kHz audio. It is based on Codec2, but has numerous improvements and has enough changes to be considered a new vocoder. It is not compatible with Codec2.

RSVC is currently available at 2400 bit/s only (referred to as RSVC 2400), but will have more bitrates added in future.

The bitstream is alpha and may change. Use matching encoder and decoder versions.

# Why pick RSVC?

RSVC is intended to provide a high quality, fully open source and patent free vocoder option, that is as good as the commercial options.

You can use RSVC in hobbyist projects, new digital two way radio modes, etc.

Before RSVC, Codec2 was the best open source vocoder suitable for running on embedded hardware such as the CPU of a two way radio. Codec2 did not have audio quality competitive with commercially available vocoders such as AMBE+2, RALCWI, TWELP etc. RSVC is designed to compete with those, while being free.

[Watch the vocoder comparison video](https://www.youtube.com/watch?v=_rXarVRgt0g)

Word error rate tests using speech transcription models show RSVC as being superior to AMBE+2 on an English language dataset.

# Note from author

I created and released this as I have a passion for this technology and its applications. If you use this in anything, please message me - I'd genuinely love to hear about your project. You can email me with my username at outlook.com.

## Build

Use CMake 3.16 or newer and a C11 compiler.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DRSVC_BUILD_CLI=ON
cmake --build build
```

The build produces the static library `librsvc.a` and the optional `rsvc`
command-line tool. The library API is in [include/rsvc.h](include/rsvc.h).
Initialize the encoder and decoder state before each stream and reuse it across
frames.

## Encode and decode

The CLI reads and writes raw streams. PCM must be mono signed 16-bit
little-endian at 8 kHz. Supply whole frames of 320 PCM bytes when encoding
and six packet bytes when decoding.

```sh
./build/rsvc 2400 encode < input.pcm > speech.rsvc
./build/rsvc 2400 decode < speech.rsvc > output.pcm
```

## Licenses

RSVC 2400 is distributed as a whole under the GNU General Public License,
version 3 (`GPL-3.0-only`). Individual files marked `GPL-3.0-or-later`
retain those terms when used separately. See [LICENSE](LICENSE).

RSVC's fixed-point codec builds on M17 Project's Codec2-mod and on Codec2 by David Rowe VK5DGR and contributors.
The bit-packing code is derived from Codec2 and carries its original Perens LLC copyright notice.
[Codec2-mod](https://github.com/M17-Project/Codec2-mod) ·
[Codec2](https://github.com/drowe67/codec2)

Under section 3 of LGPL 2.1, this release uses GPLv3 for its copies of the
LGPL-covered code incorporated into `src/codec_core.c` and `src/bits.c`.
The original LGPL 2.1 text is included for upstream reference.
[LGPL 2.1](LICENSES/LGPL-2.1-only.txt)
