# fountain_engine

Core algorithms for fountain code encoding and decoding.

## What It Provides

- **Encoder / Decoder**: Generic fountain code encoder and decoder that work with any code scheme implementing the `CodeScheme` trait.
- **Traits**: `CodeScheme` and `DataOperator` — implement these to define custom fountain codes and data backends.
- **BinaryMatrix**: Packed GF(2) matrix utilities used by the solver stack.

## Architecture

The engine is data-free by design. Instead of operating on data directly, the encoder and decoder emit a sequence of `Operation` values that a `DataOperator` executes on actual data vectors. This separation enables:

- In-memory operation (`VecDataOperater` in `fountain_operators`)
- I/O logging (`fountain_utility::io_data_operator::IoDataOperator`)
- Network streaming or any custom backend

## What's new in 2.3.0

- `CodeParams::new` asserts `k >= a`
- Package version **2.3.0** (constructor APIs same as 2.2.1)

## What's new in 2.2

- Id-centric / resident ingest: `alloc_data_id`, `add_coded_resident`, `mark_systematic_resident`, `operator_mut` / `set_operator`, `DataOperator::as_any_mut`
- Encoder `encode_into` / `encode_repair_into`
- XOR-combo ingest: `add_coded_combo` / `add_coded_combo_ids`
- Same 2.1 `SystemSolver` core (belief propagation + inactivation + GE); no profiling APIs in this package

## Solver

Encoding and decoding use `SystemSolver`: belief propagation, inactivation, and Gaussian elimination over a sparse master-system representation. This is the only solver in the published 2.x crate.

## Dependency

```toml
[dependencies]
fountain_engine = "2.3.0"
```

## License

MIT License. See [LICENSE](LICENSE).

AI / machine-learning training on this code requires a separate license
from the copyright holder; see [NOTICE](NOTICE). That notice does not
change the MIT grant for ordinary use, modification, and redistribution.

Copyright (c) 2025, 2026 Shenghao Yang.
