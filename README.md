# DigiModer - Python Implementation

Python library for encoding JT65, JT9, JT4, WSPR, FT8, FT4, and FSQ messages.

## Features

- **Pure Python 3** - No external dependencies (no NumPy required!)
- **Full compatibility** - Output matches the C++ implementation
- **All modes supported**: JT65, JT9, JT4, WSPR (Types 1, 2, 3), FT8, FT4, FSQ, FSQ-directed
- **Type hints** - Full type annotations for better IDE support

## Installation

Simply copy `digimoder.py` to your project directory. No dependencies required beyond Python 3.7+.

```bash
# Copy the module
cp digimoder.py your_project/

# Or add the directory to your Python path
export PYTHONPATH="/path/to/digimoder-py:$PYTHONPATH"
```

## Quick Start

```python
from digimoder import DigiModer

# Create encoder instance
jt = DigiModer()

# Encode JT65 message
symbols = jt.jt65_encode("CQ TEST")
print(f"JT65: {len(symbols)} symbols")

# Encode WSPR Type 1 message
symbols = jt.wspr_encode("NT7S", "CN85", 30)
print(f"WSPR: {len(symbols)} symbols")

# Convert lat/lon to Maidenhead grid
grid = jt.latlon_to_grid(47.6062, -122.3321)
print(f"Grid: {grid}")  # CN87uo
```

## API Reference

### JT65 Encoding

```python
symbols = jt.jt65_encode(message: str) -> List[int]
```

- **message**: Up to 13 characters (Type 6 message)
- **Returns**: 126 channel symbols (0-65 range)

Example:
```python
symbols = jt.jt65_encode("CQ DX NT7S")
```

### JT9 Encoding

```python
symbols = jt.jt9_encode(message: str) -> List[int]
```

- **message**: Up to 13 characters (Type 6 message)
- **Returns**: 85 channel symbols (0-8 range)

Example:
```python
symbols = jt.jt9_encode("NT7S K1JT FN20")
```

### JT4 Encoding

```python
symbols = jt.jt4_encode(message: str) -> List[int]
```

- **message**: Up to 13 characters (Type 6 message)
- **Returns**: 207 channel symbols (0-3 range)

### WSPR Encoding

```python
symbols = jt.wspr_encode(call: str, loc: str, dbm: int) -> List[int]
```

- **call**: Callsign (max 12 characters)
  - Standard callsign for Type 1
  - With `/P` or `/01` suffix for Type 2
  - With `<>` brackets for Type 3
  - With prefix like `KH6/` for Type 2
- **loc**: Maidenhead grid locator (4 or 6 characters)
- **dbm**: Power level in dBm (-30 to 60)
- **Returns**: 162 channel symbols (0-3 range)

Examples:
```python
# Type 1: Standard
symbols = jt.wspr_encode("NT7S", "CN85", 30)

# Type 2: Suffix
symbols = jt.wspr_encode("NT7S/P", "CN85", 30)

# Type 2: Two-digit suffix
symbols = jt.wspr_encode("NT7S/01", "CN85", 30)

# Type 2: Prefix
symbols = jt.wspr_encode("KH6/NT7S", "CN85", 30)

# Type 3: Hash + 6-digit grid
symbols = jt.wspr_encode("<NT7S>", "CN85NM", 30)
```

### FSQ Encoding

```python
# Non-directed
symbols = jt.fsq_encode(from_call: str, message: str) -> List[int]

# Directed
symbols = jt.fsq_dir_encode(from_call: str, to_call: str,
                            cmd: str, message: str) -> List[int]
```

- **from_call**: Sending callsign (max 20 characters)
- **to_call**: Receiving callsign (directed only, max 20 characters)
- **cmd**: Command character (directed only)
- **message**: Message text (max 130 chars non-directed, 100 chars directed)
- **Returns**: Variable length symbol list terminated with 0xFF (0-32 range)

Examples:
```python
# Non-directed
symbols = jt.fsq_encode("NT7S", "hello world")

# Directed
symbols = jt.fsq_dir_encode("NT7S", "K1JT", " ", "hello")
symbols = jt.fsq_dir_encode("NT7S", "K1JT", "?", "QTH?")
```

### FT8 Encoding

```python
symbols = jt.ft8_encode(message: str) -> List[int]
```

- **message**: FT8 message string (e.g. "CALL1 CALL2 GRID_OR_REPORT")
- **Returns**: 79 channel symbols (values 0-7)

Example:
```python
symbols = jt.ft8_encode("CQ NT7S CN87")
```

### FT4 Encoding

```python
symbols = jt.ft4_encode(message: str) -> List[int]
```

- **message**: FT4 message string (e.g. "CALL1 CALL2 GRID_OR_REPORT")
- **Returns**: 105 channel symbols (values 0-3)

Example:
```python
symbols = jt.ft4_encode("CQ NT7S CN87")
```

### Grid Conversion

```python
grid = jt.latlon_to_grid(lat: float, lon: float) -> str
```

- **lat**: Latitude in decimal degrees (-90 to 90)
- **lon**: Longitude in decimal degrees (-180 to 180)
- **Returns**: 6-character Maidenhead grid locator

Example:
```python
grid = jt.latlon_to_grid(47.6062, -122.3321)  # Seattle
# Returns: "CN87uo"
```

## Implementation Details

### No NumPy Required

This implementation uses only Python standard library features:
- Lists for arrays
- Built-in integer operations
- No matrix operations requiring NumPy
- Efficient bit manipulation using Python integers

### Compatibility with C++ Version

The Python implementation produces identical output to the C++ version for:
- JT65 encoding
- JT9 encoding
- JT4 encoding
- WSPR encoding (all types)
- FT8 encoding
- FT4 encoding
- FSQ encoding
- Grid conversion

Test comparisons verify bit-for-bit compatibility.

### Reed-Solomon Encoding

Includes a complete Reed-Solomon encoder implementation based on Phil Karn's algorithm, specifically tuned for JT65.

### Hash Functions

- **nhash**: Bob Jenkins' hashlittle hash function for WSPR Type 3
- **CRC8**: Lookup table based CRC for FSQ
- **CRC14**: Bit-by-bit CRC for FT8 (polynomial 0x2757)

### Performance

While not as fast as the C++ version, the Python implementation is efficient enough for real-time encoding:
- JT65: ~1-2ms per encode
- WSPR: ~1-2ms per encode
- JT9: ~1-2ms per encode

## Example Applications

### WSPR Beacon

```python
from digimoder import DigiModer
import time

jt = DigiModer()

# Encode WSPR message
callsign = "NT7S"
grid = "CN85"
power = 30

symbols = jt.wspr_encode(callsign, grid, power)

# Transmit symbols at 1.4648 Hz spacing
for symbol in symbols:
    frequency = base_freq + (symbol * 1.4648)
    # Set transmitter frequency here
    time.sleep(0.6827)  # 682.7ms per symbol
```

### JT65 Contact

```python
from digimoder import DigiModer

jt = DigiModer()

# Send CQ
cq_symbols = jt.jt65_encode("CQ NT7S CN87")

# Reply to call
reply_symbols = jt.jt65_encode("K1JT NT7S CN87")

# Confirm
confirm_symbols = jt.jt65_encode("K1JT NT7S R-15")
```

### Grid Locator Tool

```python
from digimoder import DigiModer

jt = DigiModer()

# Convert GPS coordinates to grid
coords = [
    (47.6062, -122.3321, "Seattle"),
    (40.7128, -74.0060, "New York"),
    (51.5074, -0.1278, "London"),
]

for lat, lon, name in coords:
    grid = jt.latlon_to_grid(lat, lon)
    print(f"{name:12s} {lat:8.4f} {lon:9.4f} -> {grid}")
```

## Contributing

This Python port maintains compatibility with the C++ version. When making changes:

1. Run the test suite to verify output matches C++
2. Add tests for new functionality
3. Maintain type hints
4. Keep it dependency-free (no NumPy!)

## License

MIT. See [LICENSE](LICENSE) for details.

## Credits

- **Original C++ library**: Jason Milldrum (NT7S)
- **Python port**: Based on C++ implementation
- **Algorithms**: WSJT software suite by Joe Taylor (K1JT)
- **Reed-Solomon**: Phil Karn (KA9Q)
- **Hash function**: Bob Jenkins

## See Also

- [Original C++ library](https://github.com/etherkit/JTEncode)
- [WSJT-X](https://sourceforge.net/p/wsjt/)
- [WSPR](http://wsprnet.org/)
