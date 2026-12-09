# RSVC

RSVC is an open source, low bitrate speech codec for mono 8 kHz audio, designed to compete with commercial vocoders like AMBE+2.

RSVC supports 600, 1200, 2400, and 3200 bit/s.

The 1200, 2400, and 3200 bit/s modes use fixed-point processing and are designed to run on low power CPUs you'd find in a handheld radio.

The 600 bit/s mode uses floating-point and needs a CPU that supports that.

The bitstream is alpha and may change. Use matching encoder and decoder versions.

# Why pick RSVC?

RSVC is intended to provide a high quality, fully open source and patent free vocoder option, that is as good as the commercial options.

You can use RSVC in hobbyist projects, new digital two way radio modes, etc.

Before RSVC, Codec2 was the best open source vocoder suitable for running on embedded hardware such as the CPU of a two way radio. Codec2 did not have audio quality competitive with commercially available vocoders such as AMBE+2, RALCWI, TWELP etc. RSVC does.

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
command-line tool. It includes all rates by default. Set `-DRSVC_RATE=<rate>`
when configuring CMake to build a single rate. If you link a single-rate
library without using its CMake target, compile your code with the same
`RSVC_RATE` definition. Set `-DRSVC_PACKED_3200=ON` to store the 3200 bit/s
LPC codebooks in packed form.

The library API is in [include/rsvc.h](include/rsvc.h). Rebuild applications
against the matching header when upgrading the library.
Initialize the encoder and decoder state before each stream and reuse it across
frames. For 600 bit/s, check the return value of the init functions and call the
corresponding destroy function after use.

The 600 and 1200 bit/s builds also include the optional transmit noise
preprocessor in [include/rsvc1200_npp.h](include/rsvc1200_npp.h).

## Encode and decode

The CLI reads and writes raw streams. PCM must be mono signed 16-bit
little-endian at 8 kHz. Supply whole PCM frames when encoding and whole packets
when decoding.

| Rate (bit/s) | Frame duration (ms) | PCM bytes per frame | Bytes per packet |
| ---: | ---: | ---: | ---: |
| 600 | 160 | 2560 | 12 |
| 1200 | 80 | 1280 | 12 |
| 2400 | 20 | 320 | 6 |
| 3200 | 20 | 320 | 8 |

```sh
./build/rsvc 2400 encode < input.pcm > speech.rsvc
./build/rsvc 2400 decode < speech.rsvc > output.pcm
```

## Licenses

RSVC 2400 is distributed as a whole under the GNU General Public License,
version 3 (`GPL-3.0-only`). Individual files marked `GPL-3.0-or-later`
retain those terms when used separately. See [LICENSE](LICENSE).

The 600 bit/s build includes Codec2 spectral code with LGPL 2.1 notices and
Kiss FFT with BSD notices. The individual source files retain their attribution
and license terms.

RSVC's fixed-point codec builds on M17 Project's Codec2-mod and on Codec2 by David Rowe VK5DGR and contributors.
The bit-packing code is derived from Codec2 and carries its original Perens LLC copyright notice.
[Codec2-mod](https://github.com/M17-Project/Codec2-mod) ·
[Codec2](https://github.com/drowe67/codec2)

Under section 3 of LGPL 2.1, this release uses GPLv3 for its copies of the
LGPL-covered code incorporated into `src/codec_core.c` and `src/bits.c`.
The original LGPL 2.1 text is included for upstream reference.
[LGPL 2.1](LICENSES/LGPL-2.1-only.txt)
