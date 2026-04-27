#!/usr/bin/env python3
"""
Python library for encoding JT65, JT9, JT4, WSPR, FT8, and FSQ messages.


Python port:
Tested against C++ library @ https://github.com/etherkit/JTEncode by Jason Milldrum <milldrum@gmail.com>
Based on the algorithms presented in the WSJT software suite.
This Python implementation does not require NumPy or any external dependencies
beyond the Python standard library.

License: MIT
"""

from typing import List, Tuple, Optional
import struct

# Constants
JT65_SYMBOL_COUNT = 126
JT9_SYMBOL_COUNT = 85
JT4_SYMBOL_COUNT = 207
WSPR_SYMBOL_COUNT = 162
FT8_SYMBOL_COUNT = 79
FT4_SYMBOL_COUNT = 105

JT65_ENCODE_COUNT = 63
JT9_ENCODE_COUNT = 69
FT8_ENCODE_COUNT = 77

JT9_BIT_COUNT = 206
JT4_BIT_COUNT = 206
WSPR_BIT_COUNT = 162
FT8_BIT_COUNT = 174


# ============================================================================
# Helper Functions
# ============================================================================

def rot(x: int, k: int) -> int:
    """Rotate left operation for 32-bit unsigned integer."""
    x = x & 0xFFFFFFFF
    return ((x << k) | (x >> (32 - k))) & 0xFFFFFFFF


def to_uint32(x: int) -> int:
    """Ensure value is 32-bit unsigned."""
    return x & 0xFFFFFFFF


# ============================================================================
# nhash implementation (Bob Jenkins' hashlittle)
# ============================================================================

def nhash(key: bytes, initval: int) -> int:
    """
    Bob Jenkins' hashlittle hash function.

    Args:
        key: Bytes to hash
        initval: Initial value for hash

    Returns:
        32-bit hash value
    """
    length = len(key)
    a = b = c = to_uint32(0xdeadbeef + length + initval)

    # Process 12-byte chunks
    i = 0
    while length > 12:
        a = to_uint32(a + struct.unpack('<I', key[i:i+4])[0])
        b = to_uint32(b + struct.unpack('<I', key[i+4:i+8])[0])
        c = to_uint32(c + struct.unpack('<I', key[i+8:i+12])[0])

        # mix
        a = to_uint32(a - c); a = to_uint32(a ^ rot(c, 4)); c = to_uint32(c + b)
        b = to_uint32(b - a); b = to_uint32(b ^ rot(a, 6)); a = to_uint32(a + c)
        c = to_uint32(c - b); c = to_uint32(c ^ rot(b, 8)); b = to_uint32(b + a)
        a = to_uint32(a - c); a = to_uint32(a ^ rot(c, 16)); c = to_uint32(c + b)
        b = to_uint32(b - a); b = to_uint32(b ^ rot(a, 19)); a = to_uint32(a + c)
        c = to_uint32(c - b); c = to_uint32(c ^ rot(b, 4)); b = to_uint32(b + a)

        length -= 12
        i += 12

    # Handle remaining bytes (each case is mutually exclusive, matching C switch/break)
    remaining = key[i:]
    n = len(remaining)
    if n == 12:
        c = to_uint32(c + struct.unpack('<I', remaining[8:12])[0])
        b = to_uint32(b + struct.unpack('<I', remaining[4:8])[0])
        a = to_uint32(a + struct.unpack('<I', remaining[0:4])[0])
    elif n == 11:
        c = to_uint32(c + (remaining[10] << 16))
        c = to_uint32(c + (remaining[9] << 8))
        c = to_uint32(c + remaining[8])
        b = to_uint32(b + struct.unpack('<I', remaining[4:8])[0])
        a = to_uint32(a + struct.unpack('<I', remaining[0:4])[0])
    elif n == 10:
        c = to_uint32(c + (remaining[9] << 8))
        c = to_uint32(c + remaining[8])
        b = to_uint32(b + struct.unpack('<I', remaining[4:8])[0])
        a = to_uint32(a + struct.unpack('<I', remaining[0:4])[0])
    elif n == 9:
        c = to_uint32(c + remaining[8])
        b = to_uint32(b + struct.unpack('<I', remaining[4:8])[0])
        a = to_uint32(a + struct.unpack('<I', remaining[0:4])[0])
    elif n == 8:
        b = to_uint32(b + struct.unpack('<I', remaining[4:8])[0])
        a = to_uint32(a + struct.unpack('<I', remaining[0:4])[0])
    elif n == 7:
        b = to_uint32(b + (remaining[6] << 16))
        b = to_uint32(b + (remaining[5] << 8))
        b = to_uint32(b + remaining[4])
        a = to_uint32(a + struct.unpack('<I', remaining[0:4])[0])
    elif n == 6:
        b = to_uint32(b + (remaining[5] << 8))
        b = to_uint32(b + remaining[4])
        a = to_uint32(a + struct.unpack('<I', remaining[0:4])[0])
    elif n == 5:
        b = to_uint32(b + remaining[4])
        a = to_uint32(a + struct.unpack('<I', remaining[0:4])[0])
    elif n == 4:
        a = to_uint32(a + struct.unpack('<I', remaining[0:4])[0])
    elif n == 3:
        a = to_uint32(a + (remaining[2] << 16))
        a = to_uint32(a + (remaining[1] << 8))
        a = to_uint32(a + remaining[0])
    elif n == 2:
        a = to_uint32(a + (remaining[1] << 8))
        a = to_uint32(a + remaining[0])
    elif n == 1:
        a = to_uint32(a + remaining[0])
    elif n == 0:
        return c

    # final mix
    c = to_uint32(c ^ b); c = to_uint32(c - rot(b, 14))
    a = to_uint32(a ^ c); a = to_uint32(a - rot(c, 11))
    b = to_uint32(b ^ a); b = to_uint32(b - rot(a, 25))
    c = to_uint32(c ^ b); c = to_uint32(c - rot(b, 16))
    a = to_uint32(a ^ c); a = to_uint32(a - rot(c, 4))
    b = to_uint32(b ^ a); b = to_uint32(b - rot(a, 14))
    c = to_uint32(c ^ b); c = to_uint32(c - rot(b, 24))

    return c


# ============================================================================
# CRC14 Implementation
# ============================================================================

class CRC14:
    """14-bit CRC calculator (polynomial 0x2757)."""

    def __init__(self, reflect_in=False, xor_in=0, reflect_out=False, xor_out=0):
        self.reflect_in = reflect_in
        self.xor_in = xor_in
        self.reflect_out = reflect_out
        self.xor_out = xor_out

    @staticmethod
    def _reflect(data: int, data_len: int) -> int:
        """Reflect bits in data."""
        ret = data & 0x01
        for i in range(1, data_len):
            data >>= 1
            ret = (ret << 1) | (data & 0x01)
        return ret

    def init(self) -> int:
        """Initialize CRC."""
        crc = self.xor_in
        for i in range(14):
            bit = crc & 0x01
            if bit:
                crc = ((crc ^ 0x2757) >> 1) | 0x2000
            else:
                crc >>= 1
        return crc & 0x3fff

    def update(self, crc: int, data: bytes) -> int:
        """Update CRC with data."""
        for byte_val in data:
            if self.reflect_in:
                c = self._reflect(byte_val, 8)
            else:
                c = byte_val

            for i in range(8):
                bit = crc & 0x2000
                crc = (crc << 1) | ((c >> (7 - i)) & 0x01)
                if bit:
                    crc ^= 0x2757
            crc &= 0x3fff
        return crc & 0x3fff

    def finalize(self, crc: int) -> int:
        """Finalize CRC calculation."""
        for i in range(14):
            bit = crc & 0x2000
            crc <<= 1
            if bit:
                crc ^= 0x2757

        if self.reflect_out:
            crc = self._reflect(crc, 14)

        return (crc ^ self.xor_out) & 0x3fff


# ============================================================================
# CRC8 lookup table
# ============================================================================

CRC8_TABLE = [
    0x00, 0x07, 0x0e, 0x09, 0x1c, 0x1b, 0x12, 0x15, 0x38, 0x3f, 0x36, 0x31,
    0x24, 0x23, 0x2a, 0x2d, 0x70, 0x77, 0x7e, 0x79, 0x6c, 0x6b, 0x62, 0x65,
    0x48, 0x4f, 0x46, 0x41, 0x54, 0x53, 0x5a, 0x5d, 0xe0, 0xe7, 0xee, 0xe9,
    0xfc, 0xfb, 0xf2, 0xf5, 0xd8, 0xdf, 0xd6, 0xd1, 0xc4, 0xc3, 0xca, 0xcd,
    0x90, 0x97, 0x9e, 0x99, 0x8c, 0x8b, 0x82, 0x85, 0xa8, 0xaf, 0xa6, 0xa1,
    0xb4, 0xb3, 0xba, 0xbd, 0xc7, 0xc0, 0xc9, 0xce, 0xdb, 0xdc, 0xd5, 0xd2,
    0xff, 0xf8, 0xf1, 0xf6, 0xe3, 0xe4, 0xed, 0xea, 0xb7, 0xb0, 0xb9, 0xbe,
    0xab, 0xac, 0xa5, 0xa2, 0x8f, 0x88, 0x81, 0x86, 0x93, 0x94, 0x9d, 0x9a,
    0x27, 0x20, 0x29, 0x2e, 0x3b, 0x3c, 0x35, 0x32, 0x1f, 0x18, 0x11, 0x16,
    0x03, 0x04, 0x0d, 0x0a, 0x57, 0x50, 0x59, 0x5e, 0x4b, 0x4c, 0x45, 0x42,
    0x6f, 0x68, 0x61, 0x66, 0x73, 0x74, 0x7d, 0x7a, 0x89, 0x8e, 0x87, 0x80,
    0x95, 0x92, 0x9b, 0x9c, 0xb1, 0xb6, 0xbf, 0xb8, 0xad, 0xaa, 0xa3, 0xa4,
    0xf9, 0xfe, 0xf7, 0xf0, 0xe5, 0xe2, 0xeb, 0xec, 0xc1, 0xc6, 0xcf, 0xc8,
    0xdd, 0xda, 0xd3, 0xd4, 0x69, 0x6e, 0x67, 0x60, 0x75, 0x72, 0x7b, 0x7c,
    0x51, 0x56, 0x5f, 0x58, 0x4d, 0x4a, 0x43, 0x44, 0x19, 0x1e, 0x17, 0x10,
    0x05, 0x02, 0x0b, 0x0c, 0x21, 0x26, 0x2f, 0x28, 0x3d, 0x3a, 0x33, 0x34,
    0x4e, 0x49, 0x40, 0x47, 0x52, 0x55, 0x5c, 0x5b, 0x76, 0x71, 0x78, 0x7f,
    0x6a, 0x6d, 0x64, 0x63, 0x3e, 0x39, 0x30, 0x37, 0x22, 0x25, 0x2c, 0x2b,
    0x06, 0x01, 0x08, 0x0f, 0x1a, 0x1d, 0x14, 0x13, 0xae, 0xa9, 0xa0, 0xa7,
    0xb2, 0xb5, 0xbc, 0xbb, 0x96, 0x91, 0x98, 0x9f, 0x8a, 0x8d, 0x84, 0x83,
    0xde, 0xd9, 0xd0, 0xd7, 0xc2, 0xc5, 0xcc, 0xcb, 0xe6, 0xe1, 0xe8, 0xef,
    0xfa, 0xfd, 0xf4, 0xf3
]

def crc8(text: str) -> int:
    """Calculate 8-bit CRC of text string."""
    crc = 0
    for ch in text:
        crc = CRC8_TABLE[crc ^ ord(ch)]
        crc &= 0xFF
    return crc


# ============================================================================
# FT8 Call hash helper (standalone, no external deps)
# ============================================================================

_ft8_call_hashes: dict = {}

def _ft8_add_call_hashes(call: str) -> list:
    """Compute 10-, 12-, and 22-bit hashes of a callsign (base-38 * Fibonacci)."""
    global _ft8_call_hashes
    chars = " 0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ/"
    call_padded = (call + "          ")[:11]
    hashes = []
    for m in [10, 12, 22]:
        x = 0
        for c in call_padded:
            x = 38 * x + chars.find(c)
            x &= (1 << 64) - 1
        x = (x * 47055833459) & ((1 << 64) - 1)
        x >>= (64 - m)
        hashes.append(x)
        _ft8_call_hashes[(x, m)] = call
    return hashes


# ============================================================================
# FT8 Generator Matrix (83 rows, stored as 91-bit integers)
# ============================================================================

# Each hex string is 23 hex digits = 92 bits; right-shift 1 to get the
# 91-bit row used for LDPC (matches the kGEN layout in the reference impl).
_FT8_GENERATOR_HEX = [
    "8329ce11bf31eaf509f27fc", "761c264e25c259335493132", "dc265902fb277c6410a1bdc",
    "1b3f417858cd2dd33ec7f62", "09fda4fee04195fd034783a", "077cccc11b8873ed5c3d48a",
    "29b62afe3ca036f4fe1a9da", "6054faf5f35d96d3b0c8c3e", "e20798e4310eed27884ae90",
    "775c9c08e80e26ddae56318", "b0b811028c2bf997213487c", "18a0c9231fc60adf5c5ea32",
    "76471e8302a0721e01b12b8", "ffbccb80ca8341fafb47b2e", "66a72a158f9325a2bf67170",
    "c4243689fe85b1c51363a18", "0dff739414d1a1b34b1c270", "15b48830636c8b99894972e",
    "29a89c0d3de81d665489b0e", "4f126f37fa51cbe61bd6b94", "99c47239d0d97d3c84e0940",
    "1919b75119765621bb4f1e8", "09db12d731faee0b86df6b8", "488fc33df43fbdeea4eafb4",
    "827423ee40b675f756eb5fe", "abe197c484cb74757144a9a", "2b500e4bc0ec5a6d2bdbdd0",
    "c474aa53d70218761669360", "8eba1a13db3390bd6718cec", "753844673a27782cc42012e",
    "06ff83a145c37035a5c1268", "3b37417858cc2dd33ec3f62", "9a4a5a28ee17ca9c324842c",
    "bc29f465309c977e89610a4", "2663ae6ddf8b5ce2bb29488", "46f231efe457034c1814418",
    "3fb2ce85abe9b0c72e06fbe", "de87481f282c153971a0a2e", "fcd7ccf23c69fa99bba1412",
    "f0261447e9490ca8e474cec", "4410115818196f95cdd7012", "088fc31df4bfbde2a4eafb4",
    "b8fef1b6307729fb0a078c0", "5afea7acccb77bbc9d99a90", "49a7016ac653f65ecdc9076",
    "1944d085be4e7da8d6cc7d0", "251f62adc4032f0ee714002", "56471f8702a0721e00b12b8",
    "2b8e4923f2dd51e2d537fa0", "6b550a40a66f4755de95c26", "a18ad28d4e27fe92a4f6c84",
    "10c2e586388cb82a3d80758", "ef34a41817ee02133db2eb0", "7e9c0c54325a9c15836e000",
    "3693e572d1fde4cdf079e86", "bfb2cec5abe1b0c72e07fbe", "7ee18230c583cccc57d4b08",
    "a066cb2fedafc9f52664126", "bb23725abc47cc5f4cc4cd2", "ded9dba3bee40c59b5609b4",
    "d9a7016ac653e6decdc9036", "9ad46aed5f707f280ab5fc4", "e5921c77822587316d7d3c2",
    "4f14da8242a8b86dca73352", "8b8b507ad467d4441df770e", "22831c9cf1169467ad04b68",
    "213b838fe2ae54c38ee7180", "5d926b6dd71f085181a4e12", "66ab79d4b29ee6e69509e56",
    "958148682d748a38dd68baa", "b8ce020cf069c32a723ab14", "f4331d6d461607e95752746",
    "6da23ba424b9596133cf9c8", "a636bcbc7b30c5fbeae67fe", "5cb0d86a07df654a9089a20",
    "f11f106848780fc9ecdd80a", "1fbb5364fb8d2c9d730d5ba", "fcb86bc70a50c9d02a5d034",
    "a534433029eac15f322e34c", "c989d9c7c3d3b8c55d75130", "7bb38b2f0186d46643ae962",
    "2644ebadeb44b9467d1f42c", "608cc857594bfbb55d69600",
]
_FT8_GENERATOR = [int(h, 16) >> 1 for h in _FT8_GENERATOR_HEX]

# FT4 uses the same LDPC(174,91) matrix as FT8, but applies a 77-bit
# scrambling vector to the message bits before CRC and LDPC encoding.
# Source: WSJT-X ft4code.f90 / weakmon/ft4.py
_FT4_SCRAMBLE = [
    0,1,0,0,1,0,1,0,0,1,0,1,1,1,1,0,1,0,0,0,1,0,0,1,1,0,1,1,0,1,0,0,
    1,0,1,1,0,0,0,0,1,0,0,0,1,0,1,0,0,1,1,1,1,0,0,1,0,1,0,1,0,1,0,1,
    1,0,1,1,1,1,1,0,0,0,1,0,1,
]

# Legacy byte-array form kept for reference (unused by current encoder).
GENERATOR_BITS = [
    [0b10000011, 0b00101001, 0b11001110, 0b00010001, 0b10111111, 0b00110001, 0b11101010, 0b11110101, 0b00001001, 0b11110010, 0b01111111, 0b11000000],
    [0b01110110, 0b00011100, 0b00100110, 0b01001110, 0b00100101, 0b11000010, 0b01011001, 0b00110011, 0b01010100, 0b10010011, 0b00010011, 0b00100000],
    [0b11011100, 0b00100110, 0b01011001, 0b00000010, 0b11111011, 0b00100111, 0b01111100, 0b01100100, 0b00010000, 0b10100001, 0b10111101, 0b11000000],
    [0b00011011, 0b00111111, 0b01000001, 0b01111000, 0b01011000, 0b11001101, 0b00101101, 0b11010011, 0b00111110, 0b11000111, 0b11110110, 0b00100000],
    [0b00001001, 0b11111101, 0b10100100, 0b11111110, 0b11100000, 0b01000001, 0b10010101, 0b11111101, 0b00000011, 0b01000111, 0b10000011, 0b10100000],
    [0b00000111, 0b01111100, 0b11001100, 0b11000001, 0b00011011, 0b10001000, 0b01110011, 0b11101101, 0b01011100, 0b00111101, 0b01001000, 0b10100000],
    [0b00101001, 0b10110110, 0b00101010, 0b11111110, 0b00111100, 0b10100000, 0b00110110, 0b11110100, 0b11111110, 0b00011010, 0b10011101, 0b10100000],
    [0b01100000, 0b01010100, 0b11111010, 0b11110101, 0b11110011, 0b01011101, 0b10010110, 0b11010011, 0b10110000, 0b11001000, 0b11000011, 0b11100000],
    [0b11100010, 0b00000111, 0b10011000, 0b11100100, 0b00110001, 0b00001110, 0b11101101, 0b00100111, 0b10001000, 0b01001010, 0b11101001, 0b00000000],
    [0b01110111, 0b01011100, 0b10011100, 0b00001000, 0b11101000, 0b00001110, 0b00100110, 0b11011101, 0b10101110, 0b01010110, 0b00110001, 0b10000000],
    [0b10110000, 0b10111000, 0b00010001, 0b00000010, 0b10001100, 0b00101011, 0b11111001, 0b10010111, 0b00100001, 0b00110100, 0b10000111, 0b11000000],
    [0b00011000, 0b10100000, 0b11001001, 0b00100011, 0b00011111, 0b11000110, 0b00001010, 0b11011111, 0b01011100, 0b01011110, 0b10100011, 0b00100000],
    [0b01110110, 0b01000111, 0b00011110, 0b10000011, 0b00000010, 0b10100000, 0b01110010, 0b00011110, 0b00000001, 0b10110001, 0b00101011, 0b10000000],
    [0b11111111, 0b10111100, 0b11001011, 0b10000000, 0b11001010, 0b10000011, 0b01000001, 0b11111010, 0b11111011, 0b01000111, 0b10110010, 0b11100000],
    [0b01100110, 0b10100111, 0b00101010, 0b00010101, 0b10001111, 0b10010011, 0b00100101, 0b10100010, 0b10111111, 0b01100111, 0b00010111, 0b00000000],
    [0b11000100, 0b00100100, 0b00110110, 0b10001001, 0b11111110, 0b10000101, 0b10110001, 0b11000101, 0b00010011, 0b01100011, 0b10100001, 0b10000000],
    [0b00001101, 0b11111111, 0b01110011, 0b10010100, 0b00010100, 0b11010001, 0b10100001, 0b10110011, 0b01001011, 0b00011100, 0b00100111, 0b00000000],
    [0b00010101, 0b10110100, 0b10001000, 0b00110000, 0b01100011, 0b01101100, 0b10001011, 0b10011001, 0b10001001, 0b01001001, 0b01110010, 0b11100000],
    [0b00101001, 0b10101000, 0b10011100, 0b00001101, 0b00111101, 0b11101000, 0b00011101, 0b01100110, 0b01010100, 0b10001001, 0b10110000, 0b11100000],
    [0b01001111, 0b00010010, 0b01101111, 0b00110111, 0b11111010, 0b01010001, 0b11001011, 0b11100110, 0b00011011, 0b11010110, 0b10111001, 0b01000000],
    [0b10011001, 0b11000100, 0b01110010, 0b00111001, 0b11010000, 0b11011001, 0b01111101, 0b00111100, 0b10000100, 0b11100000, 0b10010100, 0b00000000],
    [0b00011001, 0b00011001, 0b10110111, 0b01010001, 0b00011001, 0b01110110, 0b01010110, 0b00100001, 0b10111011, 0b01001111, 0b00011110, 0b10000000],
    [0b00001001, 0b11011011, 0b00010010, 0b11010111, 0b00110001, 0b11111010, 0b11101110, 0b00001011, 0b10000110, 0b11011111, 0b01101011, 0b10000000],
    [0b01001000, 0b10001111, 0b11000011, 0b00111101, 0b11110100, 0b00111111, 0b10111101, 0b11101110, 0b10100100, 0b11101010, 0b11111011, 0b01000000],
    [0b10000010, 0b01110100, 0b00100011, 0b11101110, 0b01000000, 0b10110110, 0b01110101, 0b11110111, 0b01010110, 0b11101011, 0b01011111, 0b11100000],
    [0b10101011, 0b11100001, 0b10010111, 0b11000100, 0b10000100, 0b11001011, 0b01110100, 0b01110101, 0b01110001, 0b01000100, 0b10101001, 0b10100000],
    [0b00101011, 0b01010000, 0b00001110, 0b01001011, 0b11000000, 0b11101100, 0b01011010, 0b01101101, 0b00101011, 0b11011011, 0b11011101, 0b00000000],
    [0b11000100, 0b01110100, 0b10101010, 0b01010011, 0b11010111, 0b00000010, 0b00011000, 0b01110110, 0b00010110, 0b01101001, 0b00110110, 0b00000000],
    [0b10001110, 0b10111010, 0b00011010, 0b00010011, 0b11011011, 0b00110011, 0b10010000, 0b10111101, 0b01100111, 0b00011000, 0b11001110, 0b11000000],
    [0b01110101, 0b00111000, 0b01000100, 0b01100111, 0b00111010, 0b00100111, 0b01111000, 0b00101100, 0b11000100, 0b00100000, 0b00010010, 0b11100000],
    [0b00000110, 0b11111111, 0b10000011, 0b10100001, 0b01000101, 0b11000011, 0b01110000, 0b00110101, 0b10100101, 0b11000001, 0b00100110, 0b10000000],
    [0b00111011, 0b00110111, 0b01000001, 0b01111000, 0b01011000, 0b11001100, 0b00101101, 0b11010011, 0b00111110, 0b11000011, 0b11110110, 0b00100000],
    [0b10011010, 0b01001010, 0b01011010, 0b00101000, 0b11101110, 0b00010111, 0b11001010, 0b10011100, 0b00110010, 0b01001000, 0b01000010, 0b11000000],
    [0b10111100, 0b00101001, 0b11110100, 0b01100101, 0b00110000, 0b10011100, 0b10010111, 0b01111110, 0b10001001, 0b01100001, 0b00001010, 0b01000000],
    [0b00100110, 0b01100011, 0b10101110, 0b01101101, 0b11011111, 0b10001011, 0b01011100, 0b11100010, 0b10111011, 0b00101001, 0b01001000, 0b10000000],
    [0b01000110, 0b11110010, 0b00110001, 0b11101111, 0b11100100, 0b01010111, 0b00000011, 0b01001100, 0b00011000, 0b00010100, 0b01000001, 0b10000000],
    [0b00111111, 0b10110010, 0b11001110, 0b10000101, 0b10101011, 0b11101001, 0b10110000, 0b11000111, 0b00101110, 0b00000110, 0b11111011, 0b11100000],
    [0b11011110, 0b10000111, 0b01001000, 0b00011111, 0b00101000, 0b00101100, 0b00010101, 0b00111001, 0b01110001, 0b10100000, 0b10100010, 0b11100000],
    [0b11111100, 0b11010111, 0b11001100, 0b11110010, 0b00111100, 0b01101001, 0b11111010, 0b10011001, 0b10111011, 0b10100001, 0b01000001, 0b00100000],
    [0b11110000, 0b00100110, 0b00010100, 0b01000111, 0b11101001, 0b01001001, 0b00001100, 0b10101000, 0b11100100, 0b01110100, 0b11001110, 0b11000000],
    [0b01000100, 0b00010000, 0b00010001, 0b01011000, 0b00011000, 0b00011001, 0b01101111, 0b10010101, 0b11001101, 0b11010111, 0b00000001, 0b00100000],
    [0b00001000, 0b10001111, 0b11000011, 0b00011101, 0b11110100, 0b10111111, 0b10111101, 0b11100010, 0b10100100, 0b11101010, 0b11111011, 0b01000000],
    [0b10111000, 0b11111110, 0b11110001, 0b10110110, 0b00110000, 0b01110111, 0b00101001, 0b11111011, 0b00001010, 0b00000111, 0b10001100, 0b00000000],
    [0b01011010, 0b11111110, 0b10100111, 0b10101100, 0b11001100, 0b10110111, 0b01111011, 0b10111100, 0b10011101, 0b10011001, 0b10101001, 0b00000000],
    [0b01001001, 0b10100111, 0b00000001, 0b01101010, 0b11000110, 0b01010011, 0b11110110, 0b01011110, 0b11001101, 0b11001001, 0b00000111, 0b01100000],
    [0b00011001, 0b01000100, 0b11010000, 0b10000101, 0b10111110, 0b01001110, 0b01111101, 0b10101000, 0b11010110, 0b11001100, 0b01111101, 0b00000000],
    [0b00100101, 0b00011111, 0b01100010, 0b10101101, 0b11000100, 0b00000011, 0b00101111, 0b00001110, 0b11100111, 0b00010100, 0b00000000, 0b00100000],
    [0b01010110, 0b01000111, 0b00011111, 0b10000111, 0b00000010, 0b10100000, 0b01110010, 0b00011110, 0b00000000, 0b10110001, 0b00101011, 0b10000000],
    [0b00101011, 0b10001110, 0b01001001, 0b00100011, 0b11110010, 0b11011101, 0b01010001, 0b11100010, 0b11010101, 0b00110111, 0b11111010, 0b00000000],
    [0b01101011, 0b01010101, 0b00001010, 0b01000000, 0b10100110, 0b01101111, 0b01000111, 0b01010101, 0b11011110, 0b10010101, 0b11000010, 0b01100000],
    [0b10100001, 0b10001010, 0b11010010, 0b10001101, 0b01001110, 0b00100111, 0b11111110, 0b10010010, 0b10100100, 0b11110110, 0b11001000, 0b01000000],
    [0b00010000, 0b11000010, 0b11100101, 0b10000110, 0b00111000, 0b10001100, 0b10111000, 0b00101010, 0b00111101, 0b10000000, 0b01110101, 0b10000000],
    [0b11101111, 0b00110100, 0b10100100, 0b00011000, 0b00010111, 0b11101110, 0b00000010, 0b00010011, 0b00111101, 0b10110010, 0b11101011, 0b00000000],
    [0b01111110, 0b10011100, 0b00001100, 0b01010100, 0b00110010, 0b01011010, 0b10011100, 0b00010101, 0b10000011, 0b01101110, 0b00000000, 0b00000000],
    [0b00110110, 0b10010011, 0b11100101, 0b01110010, 0b11010001, 0b11111101, 0b11100100, 0b11001101, 0b11110000, 0b01111001, 0b11101000, 0b01100000],
    [0b10111111, 0b10110010, 0b11001110, 0b11000101, 0b10101011, 0b11100001, 0b10110000, 0b11000111, 0b00101110, 0b00000111, 0b11111011, 0b11100000],
    [0b01111110, 0b11100001, 0b10000010, 0b00110000, 0b11000101, 0b10000011, 0b11001100, 0b11001100, 0b01010111, 0b11010100, 0b10110000, 0b10000000],
    [0b10100000, 0b01100110, 0b11001011, 0b00101111, 0b11101101, 0b10101111, 0b11001001, 0b11110101, 0b00100110, 0b01100100, 0b00010010, 0b01100000],
    [0b10111011, 0b00100011, 0b01110010, 0b01011010, 0b10111100, 0b01000111, 0b11001100, 0b01011111, 0b01001100, 0b11000100, 0b11001101, 0b00100000],
    [0b11011110, 0b11011001, 0b11011011, 0b10100011, 0b10111110, 0b11100100, 0b00001100, 0b01011001, 0b10110101, 0b01100000, 0b10011011, 0b01000000],
    [0b11011001, 0b10100111, 0b00000001, 0b01101010, 0b11000110, 0b01010011, 0b11100110, 0b11011110, 0b11001101, 0b11001001, 0b00000011, 0b01100000],
    [0b10011010, 0b11010100, 0b01101010, 0b11101101, 0b01011111, 0b01110000, 0b01111111, 0b00101000, 0b00001010, 0b10110101, 0b11111100, 0b01000000],
    [0b11100101, 0b10010010, 0b00011100, 0b01110111, 0b10000010, 0b00100101, 0b10000111, 0b00110001, 0b01101101, 0b01111101, 0b00111100, 0b00100000],
    [0b01001111, 0b00010100, 0b11011010, 0b10000010, 0b01000010, 0b10101000, 0b10111000, 0b01101101, 0b11001010, 0b01110011, 0b00110101, 0b00100000],
    [0b10001011, 0b10001011, 0b01010000, 0b01111010, 0b11010100, 0b01100111, 0b11010100, 0b01000100, 0b00011101, 0b11110111, 0b01110000, 0b11100000],
    [0b00100010, 0b10000011, 0b00011100, 0b10011100, 0b11110001, 0b00010110, 0b10010100, 0b01100111, 0b10101101, 0b00000100, 0b10110110, 0b10000000],
    [0b00100001, 0b00111011, 0b10000011, 0b10001111, 0b11100010, 0b10101110, 0b01010100, 0b11000011, 0b10001110, 0b11100111, 0b00011000, 0b00000000],
    [0b01011101, 0b10010010, 0b01101011, 0b01101101, 0b11010111, 0b00011111, 0b00001000, 0b01010001, 0b10000001, 0b10100100, 0b11100001, 0b00100000],
    [0b01100110, 0b10101011, 0b01111001, 0b11010100, 0b10110010, 0b10011110, 0b11100110, 0b11100110, 0b10010101, 0b00001001, 0b11100101, 0b01100000],
    [0b10010101, 0b10000001, 0b01001000, 0b01101000, 0b00101101, 0b01110100, 0b10001010, 0b00111000, 0b11011101, 0b01101000, 0b10111010, 0b10100000],
    [0b10111000, 0b11001110, 0b00000010, 0b00001100, 0b11110000, 0b01101001, 0b11000011, 0b00101010, 0b01110010, 0b00111010, 0b10110001, 0b01000000],
    [0b11110100, 0b00110011, 0b00011101, 0b01101101, 0b01000110, 0b00010110, 0b00000111, 0b11101001, 0b01010111, 0b01010010, 0b01110100, 0b01100000],
    [0b01101101, 0b10100010, 0b00111011, 0b10100100, 0b00100100, 0b10111001, 0b01011001, 0b01100001, 0b00110011, 0b11001111, 0b10011100, 0b10000000],
    [0b10100110, 0b00110110, 0b10111100, 0b10111100, 0b01111011, 0b00110000, 0b11000101, 0b11111011, 0b11101010, 0b11100110, 0b01111111, 0b11100000],
    [0b01011100, 0b10110000, 0b11011000, 0b01101010, 0b00000111, 0b11011111, 0b01100101, 0b01001010, 0b10010000, 0b10001001, 0b10100010, 0b00000000],
    [0b11110001, 0b00011111, 0b00010000, 0b01101000, 0b01001000, 0b01111000, 0b00001111, 0b11001001, 0b11101100, 0b11011101, 0b10000000, 0b10100000],
    [0b00011111, 0b10111011, 0b01010011, 0b01100100, 0b11111011, 0b10001101, 0b00101100, 0b10011101, 0b01110011, 0b00001101, 0b01011011, 0b10100000],
    [0b11111100, 0b10111000, 0b01101011, 0b11000111, 0b00001010, 0b01010000, 0b11001001, 0b11010000, 0b00101010, 0b01011101, 0b00000011, 0b01000000],
    [0b10100101, 0b00110100, 0b01000011, 0b00110000, 0b00101001, 0b11101010, 0b11000001, 0b01011111, 0b00110010, 0b00101110, 0b00110100, 0b11000000],
    [0b11001001, 0b10001001, 0b11011001, 0b11000111, 0b11000011, 0b11010011, 0b10111000, 0b11000101, 0b01011101, 0b01110101, 0b00010011, 0b00000000],
    [0b01111011, 0b10110011, 0b10001011, 0b00101111, 0b00000001, 0b10000110, 0b11010100, 0b01100110, 0b01000011, 0b10101110, 0b10010110, 0b00100000],
    [0b00100110, 0b01000100, 0b11101011, 0b10101101, 0b11101011, 0b01000100, 0b10111001, 0b01000110, 0b01111101, 0b00011111, 0b01000010, 0b11000000],
    [0b01100000, 0b10001100, 0b11001000, 0b01010111, 0b01011001, 0b01001011, 0b11111011, 0b10110101, 0b01011101, 0b01101001, 0b01100000, 0b00000000],
]


# ============================================================================
# FSQ Varicode Table
# ============================================================================

FSQ_CODE_TABLE = {
    ' ': (0, 0), '!': (11, 30), '"': (12, 30), '#': (13, 30),
    '$': (14, 30), '%': (15, 30), '&': (16, 30), "'": (17, 30),
    '(': (18, 30), ')': (19, 30), '*': (20, 30), '+': (21, 30),
    ',': (27, 29), '-': (22, 30), '.': (27, 0), '/': (23, 30),
    '0': (10, 30), '1': (1, 30), '2': (2, 30), '3': (3, 30),
    '4': (4, 30), '5': (5, 30), '6': (6, 30), '7': (7, 30),
    '8': (8, 30), '9': (9, 30), ':': (24, 30), ';': (25, 30),
    '<': (26, 30), '=': (0, 31), '>': (27, 30), '?': (28, 29),
    '@': (0, 29), 'A': (1, 29), 'B': (2, 29), 'C': (3, 29),
    'D': (4, 29), 'E': (5, 29), 'F': (6, 29), 'G': (7, 29),
    'H': (8, 29), 'I': (9, 29), 'J': (10, 29), 'K': (11, 29),
    'L': (12, 29), 'M': (13, 29), 'N': (14, 29), 'O': (15, 29),
    'P': (16, 29), 'Q': (17, 29), 'R': (18, 29), 'S': (19, 29),
    'T': (20, 29), 'U': (21, 29), 'V': (22, 29), 'W': (23, 29),
    'X': (24, 29), 'Y': (25, 29), 'Z': (26, 29), '[': (1, 31),
    '\\': (2, 31), ']': (3, 31), '^': (4, 31), '_': (5, 31),
    '`': (9, 31), 'a': (1, 0), 'b': (2, 0), 'c': (3, 0),
    'd': (4, 0), 'e': (5, 0), 'f': (6, 0), 'g': (7, 0),
    'h': (8, 0), 'i': (9, 0), 'j': (10, 0), 'k': (11, 0),
    'l': (12, 0), 'm': (13, 0), 'n': (14, 0), 'o': (15, 0),
    'p': (16, 0), 'q': (17, 0), 'r': (18, 0), 's': (19, 0),
    't': (20, 0), 'u': (21, 0), 'v': (22, 0), 'w': (23, 0),
    'x': (24, 0), 'y': (25, 0), 'z': (26, 0), '{': (6, 31),
    '|': (7, 31), '}': (8, 31), '~': (0, 30),
    '\x7f': (28, 31),  # DEL
    '\r': (28, 0), '\n': (28, 0),  # CR, LF
    '\x00': (28, 30),  # IDLE
    '\x08': (27, 31),  # BS
}


# ============================================================================
# JT9 Interleave Pattern
# ============================================================================

JT9I = [
    0x00, 0x80, 0x40, 0xc0, 0x20, 0xa0, 0x60, 0x10, 0x90, 0x50, 0x30, 0xb0, 0x70,
    0x08, 0x88, 0x48, 0xc8, 0x28, 0xa8, 0x68, 0x18, 0x98, 0x58, 0x38, 0xb8, 0x78,
    0x04, 0x84, 0x44, 0xc4, 0x24, 0xa4, 0x64, 0x14, 0x94, 0x54, 0x34, 0xb4, 0x74,
    0x0c, 0x8c, 0x4c, 0xcc, 0x2c, 0xac, 0x6c, 0x1c, 0x9c, 0x5c, 0x3c, 0xbc, 0x7c,
    0x02, 0x82, 0x42, 0xc2, 0x22, 0xa2, 0x62, 0x12, 0x92, 0x52, 0x32, 0xb2, 0x72,
    0x0a, 0x8a, 0x4a, 0xca, 0x2a, 0xaa, 0x6a, 0x1a, 0x9a, 0x5a, 0x3a, 0xba, 0x7a,
    0x06, 0x86, 0x46, 0xc6, 0x26, 0xa6, 0x66, 0x16, 0x96, 0x56, 0x36, 0xb6, 0x76,
    0x0e, 0x8e, 0x4e, 0x2e, 0xae, 0x6e, 0x1e, 0x9e, 0x5e, 0x3e, 0xbe, 0x7e, 0x01,
    0x81, 0x41, 0xc1, 0x21, 0xa1, 0x61, 0x11, 0x91, 0x51, 0x31, 0xb1, 0x71, 0x09,
    0x89, 0x49, 0xc9, 0x29, 0xa9, 0x69, 0x19, 0x99, 0x59, 0x39, 0xb9, 0x79, 0x05,
    0x85, 0x45, 0xc5, 0x25, 0xa5, 0x65, 0x15, 0x95, 0x55, 0x35, 0xb5, 0x75, 0x0d,
    0x8d, 0x4d, 0xcd, 0x2d, 0xad, 0x6d, 0x1d, 0x9d, 0x5d, 0x3d, 0xbd, 0x7d, 0x03,
    0x83, 0x43, 0xc3, 0x23, 0xa3, 0x63, 0x13, 0x93, 0x53, 0x33, 0xb3, 0x73, 0x0b,
    0x8b, 0x4b, 0xcb, 0x2b, 0xab, 0x6b, 0x1b, 0x9b, 0x5b, 0x3b, 0xbb, 0x7b, 0x07,
    0x87, 0x47, 0xc7, 0x27, 0xa7, 0x67, 0x17, 0x97, 0x57, 0x37, 0xb7, 0x77, 0x0f,
    0x8f, 0x4f, 0x2f, 0xaf, 0x6f, 0x1f, 0x9f, 0x5f, 0x3f, 0xbf, 0x7f
]


# ============================================================================
# Reed-Solomon Encoder
# ============================================================================

class ReedSolomon:
    """Reed-Solomon encoder for JT65."""

    def __init__(self, symsize=6, gfpoly=0x43, fcr=3, prim=1, nroots=51, pad=0):
        self.mm = symsize
        self.nn = (1 << symsize) - 1
        self.pad = pad
        self.fcr = fcr
        self.prim = prim
        self.nroots = nroots

        # Generate Galois field lookup tables
        self.alpha_to = [0] * (self.nn + 1)
        self.index_of = [0] * (self.nn + 1)

        self.index_of[0] = self.nn  # log(zero) = -inf
        self.alpha_to[self.nn] = 0  # alpha**-inf = 0

        sr = 1
        for i in range(self.nn):
            self.index_of[sr] = i
            self.alpha_to[i] = sr
            sr <<= 1
            if sr & (1 << symsize):
                sr ^= gfpoly
            sr &= self.nn

        # Form RS code generator polynomial
        self.genpoly = [0] * (nroots + 1)
        self.genpoly[0] = 1

        root = fcr * prim
        for i in range(nroots):
            self.genpoly[i + 1] = 1

            # Multiply genpoly[] by @**(root + x)
            for j in range(i, 0, -1):
                if self.genpoly[j] != 0:
                    self.genpoly[j] = self.genpoly[j-1] ^ self.alpha_to[
                        self._modnn(self.index_of[self.genpoly[j]] + root)]
                else:
                    self.genpoly[j] = self.genpoly[j-1]

            self.genpoly[0] = self.alpha_to[self._modnn(self.index_of[self.genpoly[0]] + root)]
            root += prim

        # Convert genpoly[] to index form
        for i in range(nroots + 1):
            self.genpoly[i] = self.index_of[self.genpoly[i]]

    def _modnn(self, x: int) -> int:
        """Modulo nn operation."""
        while x >= self.nn:
            x -= self.nn
            x = (x >> self.mm) + (x & self.nn)
        return x

    def encode(self, data: List[int]) -> List[int]:
        """Encode data and return parity symbols."""
        parity = [0] * self.nroots

        for i in range(len(data)):
            feedback = self.index_of[data[i] ^ parity[0]]
            if feedback != self.nn:  # feedback term is non-zero
                for j in range(1, self.nroots):
                    parity[j] ^= self.alpha_to[self._modnn(feedback + self.genpoly[self.nroots - j])]

            # Shift
            for j in range(self.nroots - 1):
                parity[j] = parity[j + 1]

            if feedback != self.nn:
                parity[self.nroots - 1] = self.alpha_to[self._modnn(feedback + self.genpoly[0])]
            else:
                parity[self.nroots - 1] = 0

        return parity


# ============================================================================
# Main DigiModer Class
# ============================================================================

class DigiModer:
    """Main encoder class for JT modes."""

    def __init__(self):
        """Initialize the encoder."""
        # Initialize Reed-Solomon encoder for JT65
        self.rs = ReedSolomon(symsize=6, gfpoly=0x43, fcr=3, prim=1, nroots=51, pad=0)
        self.callsign = ""
        self.locator = ""
        self.power = 0

    # ========================================================================
    # Character encoding functions
    # ========================================================================

    @staticmethod
    def jt_code(c: str) -> int:
        """Convert character to JT encoding."""
        if c.isdigit():
            return ord(c) - 48
        elif 'A' <= c <= 'Z':
            return ord(c) - 55
        elif c == ' ':
            return 36
        elif c == '+':
            return 37
        elif c == '-':
            return 38
        elif c == '.':
            return 39
        elif c == '/':
            return 40
        elif c == '?':
            return 41
        else:
            return 255

    @staticmethod
    def ft_code(c: str) -> int:
        """Convert character to FT encoding."""
        if c.isdigit():
            return ord(c) - 47
        elif 'A' <= c <= 'Z':
            return ord(c) - 54
        elif c == ' ':
            return 0
        elif c == '+':
            return 37
        elif c == '-':
            return 38
        elif c == '.':
            return 39
        elif c == '/':
            return 40
        elif c == '?':
            return 41
        else:
            return 255

    @staticmethod
    def wspr_code(c: str) -> int:
        """Convert character to WSPR encoding."""
        if c.isdigit():
            return ord(c) - 48
        elif c == ' ':
            return 36
        elif 'A' <= c <= 'Z':
            return ord(c) - 55
        else:
            return 36

    @staticmethod
    def gray_code(c: int) -> int:
        """Convert to Gray code."""
        return (c >> 1) ^ c

    @staticmethod
    def hex2int(ch: str) -> int:
        """Convert hex character to integer."""
        if '0' <= ch <= '9':
            return ord(ch) - ord('0')
        if 'A' <= ch <= 'F':
            return ord(ch) - ord('A') + 10
        if 'a' <= ch <= 'f':
            return ord(ch) - ord('a') + 10
        return -1

    # ========================================================================
    # Message preparation functions
    # ========================================================================

    @staticmethod
    def jt_message_prep(message: str) -> str:
        """Prepare JT message (pad and uppercase)."""
        # Pad to 13 characters
        message = message[:13].ljust(13, ' ')
        # Convert to uppercase
        return message.upper()

    @staticmethod
    def ft_message_prep(message: str) -> str:
        """Prepare FT message."""
        message = message[:13].rjust(13, ' ')
        return message.upper()

    def wspr_message_prep(self, call: str, loc: str, dbm: int):
        """Prepare WSPR message and validate inputs."""
        # Callsign validation
        call = call[:12].upper()
        for i, c in enumerate(call):
            if c not in ['/', '<', '>']:
                if not (c.isdigit() or c.isupper()):
                    call = call[:i] + ' ' + call[i+1:]

        self.callsign = call

        # Grid locator validation
        if len(loc) in [4, 6]:
            if not all(c in 'ABCDEFGHIJKLMNOPQR' for c in loc[:2].upper()):
                loc = "AA00AA"
            if not all(c.isdigit() for c in loc[2:4]):
                loc = "AA00AA"
            if len(loc) == 6:
                if not all(c in 'ABCDEFGHIJKLMNOPQRSTUVWX' for c in loc[4:6].upper()):
                    loc = "AA00AA"
        else:
            loc = "AA00AA"

        self.locator = loc.upper()

        # Power level validation
        valid_dbm = [-30, -27, -23, -20, -17, -13, -10, -7, -3,
                     0, 3, 7, 10, 13, 17, 20, 23, 27, 30, 33, 37, 40,
                     43, 47, 50, 53, 57, 60]

        if dbm > 60:
            dbm = 60

        if dbm in valid_dbm:
            self.power = dbm
        else:
            # Round down to nearest valid power
            for i in range(1, len(valid_dbm)):
                if valid_dbm[i-1] <= dbm < valid_dbm[i]:
                    self.power = valid_dbm[i-1]
                    break

    @staticmethod
    def pad_callsign(call: str) -> str:
        """Pad callsign if needed."""
        if len(call) >= 3 and call[1].isdigit() and call[2].isupper():
            # Pad with space at beginning
            call = ' ' + call[:5]
        return call[:6].ljust(6, ' ')

    # ========================================================================
    # Bit packing functions
    # ========================================================================

    def jt65_bit_packing(self, message: str) -> List[int]:
        """Pack JT65 message into bits."""
        # Calculate n1, n2, n3
        n1 = self.jt_code(message[0])
        n1 = n1 * 42 + self.jt_code(message[1])
        n1 = n1 * 42 + self.jt_code(message[2])
        n1 = n1 * 42 + self.jt_code(message[3])
        n1 = n1 * 42 + self.jt_code(message[4])

        n2 = self.jt_code(message[5])
        n2 = n2 * 42 + self.jt_code(message[6])
        n2 = n2 * 42 + self.jt_code(message[7])
        n2 = n2 * 42 + self.jt_code(message[8])
        n2 = n2 * 42 + self.jt_code(message[9])

        n3 = self.jt_code(message[10])
        n3 = n3 * 42 + self.jt_code(message[11])
        n3 = n3 * 42 + self.jt_code(message[12])

        # Pack bits
        n1 = (n1 << 1) + ((n3 >> 15) & 1)
        n2 = (n2 << 1) + ((n3 >> 16) & 1)
        n3 = (n3 & 0x7fff) + 32768  # Set freeform message flag

        c = [0] * 12
        c[0] = (n1 >> 22) & 0x3f
        c[1] = (n1 >> 16) & 0x3f
        c[2] = (n1 >> 10) & 0x3f
        c[3] = (n1 >> 4) & 0x3f
        c[4] = ((n1 & 0x0f) << 2) + ((n2 >> 26) & 0x03)
        c[5] = (n2 >> 20) & 0x3f
        c[6] = (n2 >> 14) & 0x3f
        c[7] = (n2 >> 8) & 0x3f
        c[8] = (n2 >> 2) & 0x3f
        c[9] = ((n2 & 0x03) << 4) + ((n3 >> 12) & 0x0f)
        c[10] = (n3 >> 6) & 0x3f
        c[11] = n3 & 0x3f

        return c

    def jt9_bit_packing(self, message: str) -> List[int]:
        """Pack JT9/JT4 message into bits."""
        # Calculate n1, n2, n3  (same as JT65)
        n1 = self.jt_code(message[0])
        n1 = n1 * 42 + self.jt_code(message[1])
        n1 = n1 * 42 + self.jt_code(message[2])
        n1 = n1 * 42 + self.jt_code(message[3])
        n1 = n1 * 42 + self.jt_code(message[4])

        n2 = self.jt_code(message[5])
        n2 = n2 * 42 + self.jt_code(message[6])
        n2 = n2 * 42 + self.jt_code(message[7])
        n2 = n2 * 42 + self.jt_code(message[8])
        n2 = n2 * 42 + self.jt_code(message[9])

        n3 = self.jt_code(message[10])
        n3 = n3 * 42 + self.jt_code(message[11])
        n3 = n3 * 42 + self.jt_code(message[12])

        # Pack bits
        n1 = (n1 << 1) + ((n3 >> 15) & 1)
        n2 = (n2 << 1) + ((n3 >> 16) & 1)
        n3 = (n3 & 0x7fff) + 32768

        c = [0] * 13
        c[3] = (n1 & 0x0f) << 4
        n1 >>= 4
        c[2] = n1 & 0xff
        n1 >>= 8
        c[1] = n1 & 0xff
        n1 >>= 8
        c[0] = n1 & 0xff

        c[6] = n2 & 0xff
        n2 >>= 8
        c[5] = n2 & 0xff
        n2 >>= 8
        c[4] = n2 & 0xff
        n2 >>= 8
        c[3] |= n2 & 0x0f

        c[8] = n3 & 0xff
        n3 >>= 8
        c[7] = n3 & 0xff

        c[9] = c[10] = c[11] = c[12] = 0

        return c

    def wspr_bit_packing(self) -> List[int]:
        """Pack WSPR message into bits."""
        call = self.callsign
        loc = self.locator
        power = self.power

        # Determine message type
        if call.startswith('<'):
            # Type 3 message
            bracket_pos = call.find('>')
            base_call = call[1:bracket_pos]
            hash_val = nhash(base_call.encode('utf-8'), 146) & 32767

            # Convert 6 char grid to callsign format
            temp_loc = loc[1] + loc[2] + loc[3] + loc[4] + loc[5] + loc[0]

            n = self.wspr_code(temp_loc[0])
            n = n * 36 + self.wspr_code(temp_loc[1])
            n = n * 10 + self.wspr_code(temp_loc[2])
            n = n * 27 + (self.wspr_code(temp_loc[3]) - 10)
            n = n * 27 + (self.wspr_code(temp_loc[4]) - 10)
            n = n * 27 + (self.wspr_code(temp_loc[5]) - 10)

            m = (hash_val * 128) - (power + 1) + 64

        elif '/' not in call:
            # Type 1 message
            call = self.pad_callsign(call)
            n = self.wspr_code(call[0])
            n = n * 36 + self.wspr_code(call[1])
            n = n * 10 + self.wspr_code(call[2])
            n = n * 27 + (self.wspr_code(call[3]) - 10)
            n = n * 27 + (self.wspr_code(call[4]) - 10)
            n = n * 27 + (self.wspr_code(call[5]) - 10)

            m = ((179 - 10 * (ord(loc[0]) - ord('A')) - (ord(loc[2]) - ord('0'))) * 180 +
                 (10 * (ord(loc[1]) - ord('A'))) + (ord(loc[3]) - ord('0')))
            m = (m * 128) + power + 64

        else:
            # Type 2 message
            slash_pos = call.index('/')
            suffix = call[slash_pos + 1:].rstrip()
            suffix_len = len(suffix)

            if suffix_len == 1:
                # Single character suffix
                base_call = self.pad_callsign(call[:slash_pos])
                n = self.wspr_code(base_call[0])
                n = n * 36 + self.wspr_code(base_call[1])
                n = n * 10 + self.wspr_code(base_call[2])
                n = n * 27 + (self.wspr_code(base_call[3]) - 10)
                n = n * 27 + (self.wspr_code(base_call[4]) - 10)
                n = n * 27 + (self.wspr_code(base_call[5]) - 10)

                x = call[slash_pos + 1]
                if '0' <= x <= '9':
                    x = ord(x) - 48
                elif 'A' <= x <= 'Z':
                    x = ord(x) - 55
                else:
                    x = 38

                m = 60000 - 32768 + x
                m = (m * 128) + power + 2 + 64

            elif suffix_len == 2:
                # Two-digit numerical suffix
                base_call = self.pad_callsign(call[:slash_pos])
                n = self.wspr_code(base_call[0])
                n = n * 36 + self.wspr_code(base_call[1])
                n = n * 10 + self.wspr_code(base_call[2])
                n = n * 27 + (self.wspr_code(base_call[3]) - 10)
                n = n * 27 + (self.wspr_code(base_call[4]) - 10)
                n = n * 27 + (self.wspr_code(base_call[5]) - 10)

                m = 10 * (ord(call[slash_pos + 1]) - 48) + ord(call[slash_pos + 2]) - 48
                m = 60000 + 26 + m
                m = (m * 128) + power + 2 + 64

            else:
                # Prefix
                prefix = call[:slash_pos].ljust(3, ' ')
                if len(prefix) == 2:
                    prefix = ' ' + prefix

                base_call = self.pad_callsign(call[slash_pos + 1:])
                n = self.wspr_code(base_call[0])
                n = n * 36 + self.wspr_code(base_call[1])
                n = n * 10 + self.wspr_code(base_call[2])
                n = n * 27 + (self.wspr_code(base_call[3]) - 10)
                n = n * 27 + (self.wspr_code(base_call[4]) - 10)
                n = n * 27 + (self.wspr_code(base_call[5]) - 10)

                m = 0
                for i in range(3):
                    m = 37 * m + self.wspr_code(prefix[i] if i < len(prefix) else ' ')

                if m >= 32768:
                    m -= 32768
                    m = (m * 128) + power + 2 + 64
                else:
                    m = (m * 128) + power + 1 + 64

        # Pack into bytes
        c = [0] * 11
        c[3] = (n & 0x0f) << 4
        n >>= 4
        c[2] = n & 0xff
        n >>= 8
        c[1] = n & 0xff
        n >>= 8
        c[0] = n & 0xff

        c[6] = (m & 0x03) << 6
        m >>= 2
        c[5] = m & 0xff
        m >>= 8
        c[4] = m & 0xff
        m >>= 8
        c[3] |= m & 0x0f
        c[7] = c[8] = c[9] = c[10] = 0

        return c

    # ========================================================================
    # Convolutional encoding
    # ========================================================================

    def convolve(self, data: List[int], bit_size: int) -> List[int]:
        """Convolutional encoder."""
        result = [0] * bit_size
        reg_0 = reg_1 = 0
        bit_count = 0

        for byte_val in data:
            for j in range(8):
                input_bit = 1 if ((byte_val << j) & 0x80) == 0x80 else 0

                reg_0 = (reg_0 << 1) | input_bit
                reg_1 = (reg_1 << 1) | input_bit

                # Parity for register 0
                reg_temp = reg_0 & 0xf2d05351
                parity = 0
                for _ in range(32):
                    parity ^= (reg_temp & 0x01)
                    reg_temp >>= 1
                result[bit_count] = parity
                bit_count += 1

                # Parity for register 1
                reg_temp = reg_1 & 0xe4613c47
                parity = 0
                for _ in range(32):
                    parity ^= (reg_temp & 0x01)
                    reg_temp >>= 1
                result[bit_count] = parity
                bit_count += 1

                if bit_count >= bit_size:
                    return result

        return result

    # ========================================================================
    # Interleaving functions
    # ========================================================================

    @staticmethod
    def jt65_interleave(s: List[int]) -> List[int]:
        """Interleave JT65 symbols."""
        d = [0] * JT65_ENCODE_COUNT
        for i in range(9):
            for j in range(7):
                d[j * 9 + i] = s[i * 7 + j]
        return d

    @staticmethod
    def jt9_interleave(s: List[int]) -> List[int]:
        """Interleave JT9/JT4 symbols."""
        d = [0] * JT9_BIT_COUNT
        for i in range(JT9_BIT_COUNT):
            d[JT9I[i]] = s[i]
        return d

    @staticmethod
    def wspr_interleave(s: List[int]) -> List[int]:
        """Interleave WSPR symbols."""
        d = [0] * WSPR_BIT_COUNT
        i = 0
        for j in range(255):
            # Bit reverse the index
            rev = 0
            index_temp = j
            for k in range(8):
                if index_temp & 0x01:
                    rev |= (1 << (7 - k))
                index_temp >>= 1

            if rev < WSPR_BIT_COUNT:
                d[rev] = s[i]
                i += 1

            if i >= WSPR_BIT_COUNT:
                break

        return d

    # ========================================================================
    # Gray code and pack bits
    # ========================================================================

    def jt_gray_code(self, g: List[int]) -> List[int]:
        """Apply Gray code to symbols."""
        return [self.gray_code(val) for val in g]

    @staticmethod
    def jt9_packbits(d: List[int]) -> List[int]:
        """Pack bits into 3-bit symbols."""
        a = [0] * JT9_ENCODE_COUNT
        k = 0
        for i in range(JT9_ENCODE_COUNT):
            if k < len(d):
                a[i] = (d[k] & 1) << 2
                k += 1
            if k < len(d):
                a[i] |= (d[k] & 1) << 1
                k += 1
            if k < len(d):
                a[i] |= (d[k] & 1)
                k += 1
        return a

    # ========================================================================
    # Sync vector merging
    # ========================================================================

    @staticmethod
    def jt65_merge_sync_vector(g: List[int]) -> List[int]:
        """Merge JT65 data with sync vector."""
        sync_vector = [
            1, 0, 0, 1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 1, 0, 1, 0, 0,
            0, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1, 0, 0, 1, 1, 1, 1,
            0, 1, 1, 0, 1, 1, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 1,
            0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1,
            1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1,
            0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 1, 1,
            1, 1, 1, 1, 1, 1
        ]

        symbols = [0] * JT65_SYMBOL_COUNT
        j = 0
        for i in range(JT65_SYMBOL_COUNT):
            if sync_vector[i]:
                symbols[i] = 0
            else:
                symbols[i] = g[j] + 2
                j += 1
        return symbols

    @staticmethod
    def jt9_merge_sync_vector(g: List[int]) -> List[int]:
        """Merge JT9 data with sync vector."""
        sync_vector = [
            1, 1, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0,
            0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 0, 1,
            0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 1, 0, 1
        ]

        symbols = [0] * JT9_SYMBOL_COUNT
        j = 0
        for i in range(JT9_SYMBOL_COUNT):
            if sync_vector[i]:
                symbols[i] = 0
            else:
                symbols[i] = g[j] + 1
                j += 1
        return symbols

    @staticmethod
    def jt4_merge_sync_vector(g: List[int]) -> List[int]:
        """Merge JT4 data with sync vector."""
        sync_vector = [
            0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 0,
            0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1,
            0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 0,
            1, 1, 1, 1, 1, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 0,
            0, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 1, 1, 0,
            1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0, 1, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1,
            1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 1, 1, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1,
            0, 1, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1,
            1, 1, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 1, 1,
            0, 1, 1, 1, 1, 0, 1, 0, 1
        ]

        symbols = [sync_vector[i] + (2 * g[i]) for i in range(JT4_SYMBOL_COUNT)]
        return symbols

    @staticmethod
    def wspr_merge_sync_vector(g: List[int]) -> List[int]:
        """Merge WSPR data with sync vector."""
        sync_vector = [
            1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 0, 0,
            1, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0,
            0, 0, 0, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0, 1, 0, 0, 0, 1, 1, 0, 1,
            0, 0, 0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 1, 0, 0, 1, 0,
            1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1,
            0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 1, 1, 0, 1, 0, 0, 0, 1,
            1, 1, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0,
            1, 1, 0, 1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0
        ]

        symbols = [sync_vector[i] + (2 * g[i]) for i in range(WSPR_SYMBOL_COUNT)]
        return symbols

    # ========================================================================
    # Public encoding methods
    # ========================================================================

    def jt65_encode(self, message: str) -> List[int]:
        """
        Encode JT65 message.

        Args:
            message: Message to encode (max 13 characters)

        Returns:
            List of 126 channel symbols
        """
        message = self.jt_message_prep(message)

        # Bit packing
        c = self.jt65_bit_packing(message)

        # Reed-Solomon encoding
        # Reverse data for Karn codec
        dat1 = c[::-1]
        b = self.rs.encode(dat1)

        # Reverse and combine
        s = b[::-1] + dat1[::-1]

        # Interleaving
        s = self.jt65_interleave(s)

        # Gray code
        s = self.jt_gray_code(s)

        # Merge with sync vector
        symbols = self.jt65_merge_sync_vector(s)

        return symbols

    def jt9_encode(self, message: str) -> List[int]:
        """
        Encode JT9 message.

        Args:
            message: Message to encode (max 13 characters)

        Returns:
            List of 85 channel symbols
        """
        message = self.jt_message_prep(message)

        # Bit packing
        c = self.jt9_bit_packing(message)

        # Convolutional encoding
        s = self.convolve(c, JT9_BIT_COUNT)

        # Interleaving
        s = self.jt9_interleave(s)

        # Pack into 3-bit symbols
        a = self.jt9_packbits(s)

        # Gray code
        a = self.jt_gray_code(a)

        # Merge with sync vector
        symbols = self.jt9_merge_sync_vector(a)

        return symbols

    def jt4_encode(self, message: str) -> List[int]:
        """
        Encode JT4 message.

        Args:
            message: Message to encode (max 13 characters)

        Returns:
            List of 207 channel symbols
        """
        message = self.jt_message_prep(message)

        # Bit packing
        c = self.jt9_bit_packing(message)

        # Convolutional encoding
        s = self.convolve(c, JT4_BIT_COUNT)

        # Interleaving
        s = self.jt9_interleave(s)

        # Prepend 0 bit
        s = [0] + s

        # Merge with sync vector
        symbols = self.jt4_merge_sync_vector(s)

        return symbols

    def wspr_encode(self, call: str, loc: str, dbm: int) -> List[int]:
        """
        Encode WSPR message.

        Args:
            call: Callsign (max 12 characters)
            loc: Maidenhead grid locator (4 or 6 characters)
            dbm: Power in dBm

        Returns:
            List of 162 channel symbols
        """
        self.wspr_message_prep(call, loc, dbm)

        # Bit packing
        c = self.wspr_bit_packing()

        # Convolutional encoding
        s = self.convolve(c, WSPR_BIT_COUNT)

        # Interleaving
        s = self.wspr_interleave(s)

        # Merge with sync vector
        symbols = self.wspr_merge_sync_vector(s)

        return symbols

    def fsq_encode(self, from_call: str, message: str) -> List[int]:
        """
        Encode FSQ non-directed message.

        Args:
            from_call: Callsign of sender
            message: Message to send

        Returns:
            List of symbols terminated with 0xFF
        """
        tx_buffer = f"  \n{from_call}: {message}"
        symbols = []
        cur_tone = 0

        for ch in tx_buffer:
            if ch in FSQ_CODE_TABLE:
                vcode1, vcode2 = FSQ_CODE_TABLE[ch]

                if vcode2 == 0:
                    # Lowercase - single tone
                    cur_tone = (cur_tone + vcode1 + 1) % 33
                    symbols.append(cur_tone)
                else:
                    # Uppercase or special - two tones
                    cur_tone = (cur_tone + vcode1 + 1) % 33
                    symbols.append(cur_tone)
                    cur_tone = (cur_tone + vcode2 + 1) % 33
                    symbols.append(cur_tone)

        symbols.append(0xFF)
        return symbols

    def fsq_dir_encode(self, from_call: str, to_call: str, cmd: str, message: str) -> List[int]:
        """
        Encode FSQ directed message.

        Args:
            from_call: Callsign sending message
            to_call: Callsign receiving message
            cmd: Command character
            message: Message text

        Returns:
            List of symbols terminated with 0xFF
        """
        from_call_crc = crc8(from_call)
        tx_buffer = f"  \n{from_call}:{from_call_crc:02x}{to_call}{cmd}{message}  \b  "

        symbols = []
        cur_tone = 0

        for ch in tx_buffer:
            if ch in FSQ_CODE_TABLE:
                vcode1, vcode2 = FSQ_CODE_TABLE[ch]

                if vcode2 == 0:
                    cur_tone = (cur_tone + vcode1 + 1) % 33
                    symbols.append(cur_tone)
                else:
                    cur_tone = (cur_tone + vcode1 + 1) % 33
                    symbols.append(cur_tone)
                    cur_tone = (cur_tone + vcode2 + 1) % 33
                    symbols.append(cur_tone)

        symbols.append(0xFF)
        return symbols

    def ft8_encode(self, message: str) -> List[int]:
        """
        Encode an FT8 message into 79 channel symbols.

        Accepts a standard FT8 message string: "CALL1 CALL2 GRID_OR_REPORT"

        Args:
            message: Message string with space-separated fields

        Returns:
            List of 79 channel symbols (values 0-7)
        """
        parts = message.strip().upper().split()
        if len(parts) < 2:
            raise ValueError("FT8 message must have at least two fields")
        c1 = parts[0]
        c2 = parts[1]
        gr = parts[2] if len(parts) >= 3 else ""
        bits77 = self._pack_ft8_message(c1, c2, gr)
        bits91 = self._ft8_append_crc(bits77)
        bits174 = self._ft8_ldpc_encode(bits91)
        return self._ft8_merge_sync_vector(bits174)

    def ft4_encode(self, message: str) -> List[int]:
        """
        Encode an FT4 message into 105 channel symbols.

        FT4 uses 4-GFSK at 20.833 baud (symbol period 48 ms), tone spacing
        20.833 Hz, and 105 channel symbols arranged as:
          R  Sa(4)  D1(29)  Sb(4)  D2(29)  Sc(4)  D3(29)  Sd(4)  R
        where R is a ramp-up/down symbol (tone 0) and Sa-Sd are Costas arrays.

        Same 77-bit message packing and LDPC(174,91) as FT8, but message bits
        are XOR-scrambled before CRC/LDPC, and 2-bit Gray coding maps to
        4-FSK symbols [0,1,3,2].

        Args:
            message: Message string "CALL1 CALL2 GRID_OR_REPORT"

        Returns:
            List of 105 channel symbols (values 0-3)
        """
        parts = message.strip().upper().split()
        if len(parts) < 2:
            raise ValueError("FT4 message must have at least two fields")
        c1 = parts[0]
        c2 = parts[1]
        gr = parts[2] if len(parts) >= 3 else ""
        bits77 = self._pack_ft8_message(c1, c2, gr)
        bits77_scrambled = self._ft4_scramble(bits77)
        bits91 = self._ft8_append_crc(bits77_scrambled)
        bits174 = self._ft8_ldpc_encode(bits91)
        return self._ft4_merge_sync_vector(bits174)

    @staticmethod
    def _ft4_scramble(bits77: int) -> int:
        """XOR the 77-bit message integer with the FT4 scrambling vector."""
        scramble_int = 0
        for s in _FT4_SCRAMBLE:
            scramble_int = (scramble_int << 1) | s
        return bits77 ^ scramble_int

    @staticmethod
    def _ft4_merge_sync_vector(bits174: int) -> List[int]:
        """Gray-encode 174 bits into 87 data symbols (4-FSK), then frame with Costas + ramp.

        Layout (105 symbols):
          [R] [Sa:4] [D1:29] [Sb:4] [D2:29] [Sc:4] [D3:29] [Sd:4] [R]
        """
        gray4 = [0, 1, 3, 2]
        data_syms = []
        tmp = bits174
        for _ in range(87):
            data_syms.insert(0, gray4[tmp & 0x3])
            tmp >>= 2
        sa = [0, 1, 3, 2]
        sb = [1, 0, 2, 3]
        sc = [2, 3, 1, 0]
        sd = [3, 2, 0, 1]
        return ([0] + sa + data_syms[:29] + sb + data_syms[29:58] +
                sc + data_syms[58:87] + sd + [0])

    # ------------------------------------------------------------------
    # FT8 callsign / report / grid packers
    # ------------------------------------------------------------------

    @staticmethod
    def _pack_ft8_c28(call: str) -> Tuple[int, int]:
        """Pack a callsign into a 28-bit integer.  Returns (c28, p1)."""
        if '/' in call and not call.endswith('/P') and not call.endswith('/R'):
            return -1, 0
        tkns = ['DE', 'QRZ', 'CQ']
        if call in tkns:
            return tkns.index(call), 0
        p1 = 1 if call[-2:] in ('/P', '/R') else 0
        call = call.replace('/P', '').replace('/R', '')
        if len(call) > 6:
            return -1, 0
        prepend_space = '' if (len(call) >= 3 and call[2].isdigit()) else ' '
        call = (prepend_space + call + '  ')[:6]
        a = ' 0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ'
        b = ' ABCDEFGHIJKLMNOPQRSTUVWXYZ'
        try:
            x = [a.index(call[0]), a.index(call[1]) - 1, a.index(call[2]) - 1,
                 b.index(call[3]), b.index(call[4]), b.index(call[5]), 1]
        except ValueError:
            return -1, 0
        y = [36*10*27*27*27, 10*27*27*27, 27*27*27, 27*27, 27, 1, 2_063_592 + 4_194_304]
        c28 = sum(xi * yi for xi, yi in zip(x, y))
        return c28, p1

    @staticmethod
    def _pack_ft8_c58(call: str) -> int:
        """Pack up to 11 characters into a 58-bit base-38 integer."""
        chars = " 0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ/"
        n58 = 0
        call = (call + "          ")[:11]
        for c in call:
            n58 = n58 * 38 + chars.index(c)
        return n58

    @staticmethod
    def _pack_ft8_g15(txt: str) -> Tuple[int, int]:
        """Pack a grid square or signal report into a 15-bit integer.  Returns (g15, ir)."""
        ir = 0
        if txt.startswith('-') or txt.startswith('+'):
            return 32400 + 35 + int(txt), ir
        if txt.startswith('R-') or txt.startswith('R+'):
            ir = 1
            return 32400 + 35 + int(txt[1:]), ir
        if txt == 'RRR':  return 32402, ir
        if txt == 'RR73': return 32403, ir
        if txt == '73':   return 32404, ir
        if len(txt) != 4:
            return 0, ir
        v  = (ord(txt[0].upper()) - 65)
        v  = v * 18 + (ord(txt[1].upper()) - 65)
        v  = v * 10 + int(txt[2])
        v  = v * 10 + int(txt[3])
        return int(v), ir

    def _pack_ft8_message(self, c1: str, c2: str, gr: str) -> int:
        """Assemble a 77-bit FT8 message integer from two callsigns and a grid/report."""
        c28a, p1a = self._pack_ft8_c28(c1)
        c28b, p1b = self._pack_ft8_c28(c2)
        g15, ir   = self._pack_ft8_g15(gr)
        i3 = 2 if c1.endswith('/P') or c2.endswith('/P') else 1

        if c28a >= 0 and c28b >= 0:
            # Type 1/2: two standard callsigns
            # Bit layout (MSB first): [c28a:28][p1a:1][c28b:28][p1b:1][ir:1][g15:15][i3:3] = 77 bits
            bits77 = ((c28a << 49) | (p1a << 48) |
                      (c28b << 20) | (p1b << 19) |
                      (ir   << 18) | (g15 << 3)  | i3)
        else:
            # Type 4: one hashed callsign + one full base-38 callsign
            i3 = 4
            if c28b < 0:
                full_call, hash_call = c1, c2
            else:
                full_call, hash_call = c2, c1
            c58    = self._pack_ft8_c58(full_call)
            hashes = _ft8_add_call_hashes(hash_call)
            swp    = 1 if hash_call == c2 else 0
            rrr    = 0
            if gr in ('RRR', 'RR73', '73'):
                rrr = ('', 'RRR', 'RR73', '73').index(gr)
            cq_ = 0
            bits77 = ((hashes[1] << (58+1+2+1+3)) | (c58 << (1+2+1+3)) |
                      (swp << (2+1+3))             | (rrr << (1+3))     |
                      (cq_ << 3)                   | i3)
        return bits77

    # ------------------------------------------------------------------
    # FT8 CRC / LDPC / symbol helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _ft8_append_crc(bits77: int) -> int:
        """Append a 14-bit CRC to a 77-bit message, returning a 91-bit integer.

        Mirrors ftx_compute_crc(a91, 82) from the WSJT-X reference implementation:
        standard MSB-first CRC-14 with poly 0x2757, initial remainder 0,
        processing 82 bits (77 message bits + 5 zero-padding bits).
        """
        poly    = 0x2757
        topbit  = 1 << 13
        mask14  = 0x3FFF

        # Pack bits77 into bytes (MSB first), zeros after bit 76
        payload = []
        for i in range(12):
            byte = 0
            for bit in range(8):
                idx = i * 8 + bit
                byte = (byte << 1) | ((bits77 >> (76 - idx)) & 1 if idx < 77 else 0)
            payload.append(byte)

        # ftx_compute_crc: byte-at-a-time, process exactly 82 bits
        remainder = 0
        for idx_bit in range(82):
            if idx_bit % 8 == 0:
                remainder ^= (payload[idx_bit // 8] << 6) & mask14
            if remainder & topbit:
                remainder = ((remainder << 1) ^ poly) & mask14
            else:
                remainder = (remainder << 1) & mask14

        return (bits77 << 14) | remainder

    @staticmethod
    def _ft8_ldpc_encode(bits91: int) -> int:
        """LDPC-encode a 91-bit integer into a 174-bit integer."""
        parity = 0
        for row in _FT8_GENERATOR:
            bit = bin(bits91 & row).count('1') & 1
            parity = (parity << 1) | bit
        return (bits91 << 83) | parity

    @staticmethod
    def _ft8_merge_sync_vector(bits174: int) -> List[int]:
        """Gray-encode 174 bits into 58 data symbols, then interleave Costas arrays."""
        gray_seq = [0, 1, 3, 2, 5, 6, 4, 7]
        data_syms = []
        tmp = bits174
        for _ in range(58):
            data_syms.insert(0, gray_seq[tmp & 0x7])
            tmp >>= 3
        costas = [3, 1, 4, 0, 6, 5, 2]
        return costas + data_syms[:29] + costas + data_syms[29:] + costas

    def latlon_to_grid(self, lat: float, lon: float) -> str:
        """
        Convert latitude/longitude to Maidenhead grid locator.

        Args:
            lat: Latitude in decimal degrees
            lon: Longitude in decimal degrees

        Returns:
            6-character Maidenhead grid locator
        """
        # Bounds checking
        lat = max(-90.0, min(90.0, lat))
        lon = max(-180.0, min(180.0, lon))

        # Normalize
        lon += 180.0
        lat += 90.0

        # First pair
        grid0 = chr(int(lon / 20) + ord('A'))
        grid1 = chr(int(lat / 10) + ord('A'))

        # Second pair
        lon = lon - (int(lon / 20) * 20)
        lat = lat - (int(lat / 10) * 10)
        grid2 = chr(int(lon / 2) + ord('0'))
        grid3 = chr(int(lat) + ord('0'))

        # Third pair
        lon = lon - (int(lon / 2) * 2)
        lat = lat - int(lat)
        grid4 = chr(int(lon * 12) + ord('a'))
        grid5 = chr(int(lat * 24) + ord('a'))

        return grid0 + grid1 + grid2 + grid3 + grid4 + grid5


if __name__ == '__main__':
    import argparse

    # Dial frequencies (Hz) for each band, per mode
    _FT8_DIAL = {
        '160m': 1.840e6,  '80m': 3.573e6,   '60m': 5.357e6,
        '40m':  7.074e6,  '30m': 10.136e6,  '20m': 14.074e6,
        '17m':  18.100e6, '15m': 21.074e6,  '12m': 24.915e6,
        '10m':  28.074e6, '6m':  50.313e6,  '4m':  70.154e6,
        '2m':  144.174e6, '70cm': 432065000
    }
    # Dial frequencies derived from WSPR center frequencies (center - 1500 Hz),
    # so that a 1500 Hz audio offset lands on the center of the WSPR sub-band.
    # Center frequencies sourced from: https://wsprnet.org band plan / si5351 reference.
    _WSPR_DIAL = {
        '2200m': 136000.0,    # center 137500
        '600m':  474200.0,    # center 475700
        '160m':  1836600.0,   # center 1838100
        '80m':   3568600.0,   # center 3570100
        '60m':   5287200.0,   # center 5288700
        '40m':   7038600.0,   # center 7040100
        '30m':   10138700.0,  # center 10140200
        '20m':   14095600.0,  # center 14097100
        '17m':   18104600.0,  # center 18106100
        '15m':   21094600.0,  # center 21096100
        '12m':   24924600.0,  # center 24926100
        '10m':   28124600.0,  # center 28126100
        '6m':    50293000.0,  # center 50294500
        '4m':    70091000.0,  # center 70092500
        '2m':    144489000.0, # center 144490500
    }

    # FT4 dial frequencies (Hz) — different from FT8, per WSJT-X FrequencyList.cpp
    _FT4_DIAL = {
        '80m': 3.575e6,   '40m': 7.0475e6,  '30m': 10.140e6,
        '20m': 14.080e6,  '17m': 18.104e6,  '15m': 21.140e6,
        '12m': 24.919e6,  '10m': 28.180e6,  '6m':  50.318e6,
        '2m':  144.170e6,
    }

    parser = argparse.ArgumentParser(
        description='Encode FT8, FT4, or WSPR messages and output frequency,duration CSV')
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--ft8',  action='store_true')
    mode.add_argument('--ft4',  action='store_true')
    mode.add_argument('--wspr', action='store_true')

    all_bands = dict.fromkeys(list(_FT8_DIAL.keys()) + list(_WSPR_DIAL.keys()) + list(_FT4_DIAL.keys()))  # ordered union
    band_grp = parser.add_mutually_exclusive_group(required=False)
    for b in all_bands:
        band_grp.add_argument(f'--{b}', dest='band', action='store_const', const=b)
    band_grp.add_argument('--freq', type=float, dest='dial_freq', metavar='HZ',
                          help='Arbitrary dial frequency in Hz (e.g. --freq 14074000); '
                               'implies --offset 0 unless --offset is also given')

    parser.add_argument('--offset', type=float, default=None,
                        help='Audio offset in Hz from dial frequency (default: 1500 Hz for both modes)')
    parser.add_argument('--dbm', type=int, default=13,
                        help='TX power in dBm for WSPR (default: 13)')
    parser.add_argument('--wait', action='store_true',
                        help='Sleep until the next TX window before encoding and printing '
                             '(even minute for WSPR, 15-second boundary for FT8)')
    parser.add_argument('--harmonic', type=int, default=1, metavar='N',
                        help='Use Nth harmonic: divide all output frequencies by N '
                             '(e.g. --harmonic 3 with --2m drives Si5351 at 2m/3 ≈ 48 MHz)')

    # Positional args vary by mode; parse remainder manually after known args
    parser.add_argument('args', nargs=argparse.REMAINDER)
    opts = parser.parse_args()

    # Resolve dial frequency: --freq overrides band tables, one of the two is required
    if opts.dial_freq is not None:
        dial_override = opts.dial_freq
        opts.band = f'{opts.dial_freq/1e6:.4f}MHz'  # label for status line
    elif opts.band is not None:
        dial_override = None  # resolved per-mode below
    else:
        parser.error('one of a band flag (--20m, --15m, …) or --freq is required')

    jt = DigiModer()
    rest = opts.args

    import sys, time, datetime

    if opts.wait:
        t = time.time()
        window = 120.0 if opts.wspr else (7.5 if opts.ft4 else 15.0)
        sleep_sec = window - (t % window)
        if sleep_sec < 1.0:
            sleep_sec += window
        time.sleep(sleep_sec - 0.1)

    tx_time = datetime.datetime.now(datetime.timezone.utc)
    mode = 'WSPR' if opts.wspr else ('FT4' if opts.ft4 else 'FT8')
    h = opts.harmonic
    if h < 1:
        parser.error('--harmonic must be >= 1')
    harmonic_note = f'  (÷{h} for harmonic {h})' if h > 1 else ''

    if opts.ft8 or opts.ft4:
        if len(rest) < 3:
            parser.error(f'{mode} requires: CALL1 CALL2 GRID_OR_REPORT')
        c1, c2, gr = rest[0].upper(), rest[1].upper(), rest[2].upper()
        dial_table = _FT4_DIAL if opts.ft4 else _FT8_DIAL
        if dial_override is not None:
            dial = dial_override
        elif opts.band not in dial_table:
            parser.error(f'--{opts.band} is not a supported {mode} band')
        else:
            dial = dial_table[opts.band]
        offset  = opts.offset if opts.offset is not None else (0.0 if dial_override else 1500.0)
        center  = dial + offset
        if opts.ft4:
            symbols = jt.ft4_encode(f'{c1} {c2} {gr}')
            tone_spacing = 20.8333  # Hz (= 12000/576)
            symbol_dur = 48  # ms (= 1000/20.8333)
        else:
            symbols = jt.ft8_encode(f'{c1} {c2} {gr}')
            tone_spacing = 6.25
            symbol_dur = 160
        print(f'[{tx_time:%H:%M:%S} UTC]  {mode} {opts.band}  center {center/1e6:.4f} MHz  '
              f'{len(symbols)} symbols  "{c1} {c2} {gr}"{harmonic_note}', file=sys.stderr)
        for s in symbols:
            print(f'{(dial + offset + s * tone_spacing) / h:.2f}, {symbol_dur}')

    else:  # wspr
        if len(rest) < 2:
            parser.error('WSPR requires: CALL GRID  (and optionally --dbm)')
        call, grid = rest[0].upper(), rest[1].upper()
        if dial_override is not None:
            center = dial_override
            base   = dial_override if opts.offset is None else dial_override + opts.offset
        else:
            center = _WSPR_DIAL[opts.band] + 1500.0
            if opts.offset is not None:
                base = _WSPR_DIAL[opts.band] + opts.offset
            else:
                import random
                base = center + random.randint(-100, 100) - 100.0
        symbols = jt.wspr_encode(call, grid, opts.dbm)
        print(f'[{tx_time:%H:%M:%S} UTC]  {mode} {opts.band}  center {center/1e6:.4f} MHz  '
              f'{len(symbols)} symbols  {call} {grid} {opts.dbm}dBm{harmonic_note}', file=sys.stderr)
        # WSPR: tone spacing 12000/8192 ≈ 1.4648 Hz, symbol duration 683 ms
        tone_step = 12000.0 / 8192.0
        for s in symbols:
            print(f'{(base + s * tone_step) / h:.6f}, 683')
