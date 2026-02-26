# Deacon WASM

This directory contains the WebAssembly build configuration for deacon.

## Building

```bash
# Build for web
wasm-pack build --target web

# Build for node (alternative target)
wasm-pack build --target nodejs
```

## Testing

Run the test suite in Chrome:

```bash
wasm-pack test --chrome --headless
```

You can also run tests in Firefox or Safari by specifying the browser:

```bash
wasm-pack test --firefox
wasm-pack test --safari
```

## Usage from JavaScript

The WASM module exposes a simple API for filtering sequences:

```javascript
import init, { filter_sequences } from './pkg/deacon.js';

async function run() {
    await init();
    
    // Create filter configuration
    const minimizers = new Uint8Array(...); // Load your minimizer index
    const config = new WasmFilterConfig(minimizers, 2, 0.01, 0, false);
    
    // Create sequences to filter
    const sequences = [
        { sequence: "AAAA", quality: null, name: "seq1" }
    ];
    
    // Run filtering
    const result = filter_sequences(config, JSON.stringify(sequences));
    console.log(result);
}

run();
```

## API Reference

### Classes

#### `WasmFilterConfig`
Configuration for sequence filtering.

* `new(minimizers: Uint8Array, abs_threshold: number, rel_threshold: number, prefix_length: number, deplete: boolean)`
* Creates a new filter configuration

#### `FxSequenceData`
Sequence data structure.

* `name: string` - Sequence name
* `sequence: string` - Sequence bytes
* `quality: string|null` - Quality scores (optional)

### Functions

#### `filter_sequences(config: WasmFilterConfig, sequencesJson: string): string`
Filter sequences using the minimizer index.

Returns a JSON string containing:
```json
{
    "filtered_sequences": [...],  // Sequences that passed the filter
    "removed_sequences": [...]    // Sequences that were removed
}
```

#### `version(): string`
Get the library version.

#### `is_browser(): boolean`
Check if running in a browser environment.

## Notes

1. The minimizer index must be provided as a serialized byte array
2. Quality scores are optional and can be null
3. The prefix_length parameter truncates sequences to that length before filtering
4. The deplete parameter controls whether sequences are kept or removed based on matching

## Compatibility

This WASM module is designed to work in both browser and Node.js environments.
