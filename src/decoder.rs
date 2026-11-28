// Copyright (c) 2025 Shenghao Yang. All rights reserved.
// Licensed under the MIT License. See LICENSE for details.

use crate::core::system_solver::SystemSolver;
use crate::data_manager::DataManager;
use crate::traits::{CodeScheme, DataOperator};
use crate::types::{CodeParams, CodeType, DecodeStatus, DegreeSetFn, SolverType};

/// Fountain code decoder using BP + inactivation + Gaussian elimination.
///
/// Accepts coded vectors one at a time and attempts to recover the original
/// source vectors. Supports both systematic and ordinary decoding modes.
pub struct Decoder {
    params: CodeParams,
    /// Public access to the underlying data manager for retrieving results.
    pub manager: DataManager,
    solver: SystemSolver,
    received_msg_vectors: Option<Vec<bool>>,
    gen_degree_set: Option<DegreeSetFn>,
}

impl Decoder {
    /// Creates a new decoder from a code scheme, without a data operator.
    pub fn new<T: CodeScheme>(custom: &T) -> Self {
        let num_source = custom.get_params().k;
        Self::new_with_num_source(custom, num_source)
    }

    /// Creates a decoder with application source count K (payload symbols).
    ///
    /// Internal block size remains `scheme.get_params().k` (K′). When `num_source < K′`,
    /// implicit padding is installed during solver initialization.
    pub fn new_with_num_source<T: CodeScheme>(custom: &T, num_source: usize) -> Self {
        let manager = DataManager::new();
        Self::initialize(custom, manager, num_source)
    }

    /// Creates a new decoder with a data operator for immediate operation execution.
    pub fn new_with_operator<T: CodeScheme>(custom: &T, operator: Box<dyn DataOperator>) -> Self {
        let num_source = custom.get_params().k;
        Self::new_with_operator_and_num_source(custom, operator, num_source)
    }

    /// Like [`Self::new_with_num_source`], with a data operator attached.
    pub fn new_with_operator_and_num_source<T: CodeScheme>(
        custom: &T,
        operator: Box<dyn DataOperator>,
        num_source: usize,
    ) -> Self {
        let manager = DataManager::new_with_operator(operator);
        Self::initialize(custom, manager, num_source)
    }

    /// Like [`Self::new_with_operator`], but does not record operations (execute-only).
    pub fn new_with_operator_execute_only<T: CodeScheme>(
        custom: &T,
        operator: Box<dyn DataOperator>,
    ) -> Self {
        let num_source = custom.get_params().k;
        Self::new_with_operator_execute_only_and_num_source(custom, operator, num_source)
    }

    /// Like [`Self::new_with_operator_and_num_source`], but skips recording operations.
    pub fn new_with_operator_execute_only_and_num_source<T: CodeScheme>(
        custom: &T,
        operator: Box<dyn DataOperator>,
        num_source: usize,
    ) -> Self {
        let manager = DataManager::new_with_operator_execute_only(operator);
        Self::initialize(custom, manager, num_source)
    }

    fn initialize<T: CodeScheme>(custom: &T, mut manager: DataManager, num_source: usize) -> Self {
        let params = custom.get_params();
        let mut data_ids = Option::None;
        let mut gen_degree_set = Option::None;
        let code_type = custom.code_type();
        let solver_type = match code_type {
            CodeType::Systematic => SolverType::SysDec,
            CodeType::Ordinary => SolverType::OrdDec,
        };
        manager.config_from(params.clone(), solver_type);
        manager.set_num_source(num_source);

        if code_type == CodeType::Systematic {
            //dbg!("systematic decoding");
            data_ids = Some(vec![false; num_source]);
            gen_degree_set = Some(custom.create_degree_set_fn());
        } else {
            //dbg!("ordinary decoding");
        }
        let solver = SystemSolver::new(custom, &mut manager, solver_type);
        Self {
            params,
            manager,
            solver,
            received_msg_vectors: data_ids,
            gen_degree_set,
        }
    }

    /*
    pub fn get_operations(&self) -> &[Operation] {
        self.manager.get_operations()
    }

    pub fn clear_operations(&mut self) {
        self.manager.clear_operations()
    }

    pub fn move_new_operations(&mut self) -> Vec<Operation> {
        self.manager.move_new_operations()
    }

    pub fn move_operator(&mut self) -> Box<dyn DataOperator> {
        self.manager.move_operator()
    }
    */

    /// Returns the current decode status, accounting for systematic direct reception.
    pub fn decode_status(&self) -> DecodeStatus {
        if let Some(received_msg_vectors) = self.received_msg_vectors.as_ref() {
            let num_received = received_msg_vectors.iter().filter(|&id| *id).count();
            if num_received == self.manager.num_source() {
                return DecodeStatus::Decoded;
            }
        }
        self.solver.status
    }

    /// Inserts a coded vector's data and feeds it to the solver. Returns the updated decode status.
    pub fn add_coded_vector(&mut self, coded_id: usize, vector: &[u8]) -> DecodeStatus {
        self.manager.insert_coded_vector(coded_id, vector);
        self.add_coded_id(coded_id)
    }

    /// Feeds a previously-inserted coded vector ID to the solver. Returns the updated decode status.
    pub fn add_coded_id(&mut self, coded_id: usize) -> DecodeStatus {
        let data_id = self.manager.insert_coded_id(coded_id);
        self.manager.add_coded_vector(coded_id, data_id);

    self.feed_after_mapping(coded_id, data_id, true)
    }

    /// Allocate a fresh data id for caller-managed resident payloads.
    pub fn alloc_data_id(&mut self) -> usize {
        self.manager.alloc_data_id()
    }

    pub fn insert_data_vector(&mut self, data_id: usize, vector: &[u8]) {
        self.manager.insert_data_vector(data_id, vector);
    }

    pub fn get_data_vector(&self, data_id: usize) -> &[u8] {
        self.manager.get_data_vector(data_id)
    }

    pub fn data_id_of_coded_vector(&self, coded_id: usize) -> Option<usize> {
        self.manager.data_id_of_coded_vector(coded_id)
    }

    pub fn set_operator(&mut self, operator: Box<dyn DataOperator>) {
        self.manager.set_operator(operator);
    }

    pub fn operator_mut(&mut self) -> Option<&mut dyn DataOperator> {
        self.manager.operator_mut()
    }

    pub fn move_operator(&mut self) -> Box<dyn DataOperator> {
        self.manager.move_operator()
    }

    pub fn move_new_operations(&mut self) -> Vec<crate::types::Operation> {
        self.manager.move_new_operations()
    }

    /// Mark that message slot `msg_id` already holds the systematic source (no copy).
    ///
    /// The solver may move/remove equation RHS ids during peel. A scratch alias (or
    /// copy) is fed to the solver so the live message slot stays readable after
    /// decode — matching the copy-ingest path where payload is inserted at a high
    /// id and then copied into the message slot.
    pub fn mark_systematic_resident(&mut self, msg_id: usize) -> DecodeStatus {
        let num_msg = self.manager.num_source();
        assert!(
            self.received_msg_vectors.is_some(),
            "mark_systematic_resident requires systematic (SysDec) mode"
        );
        assert!(
            msg_id < num_msg,
            "msg_id {msg_id} out of range for num_source={num_msg}"
        );
        if self.manager.data_id_of_coded_vector(msg_id).is_none() {
            self.manager.assign_data_id(msg_id, msg_id);
        }
        // Keep msg_id stable for take/export; peel mutates solver RHS only.
        let solver_id = self.manager.alloc_data_id();
        self.manager.alias_or_copy_to(msg_id, solver_id);
        self.manager.add_coded_vector(msg_id, solver_id);
        self.feed_after_mapping(msg_id, solver_id, false)
    }

    /// Register an already-resident payload at `data_id` (no copy).
    pub fn add_coded_resident(&mut self, coded_id: usize, data_id: usize) -> DecodeStatus {
        let num_msg = self.manager.num_source();
        if self.received_msg_vectors.is_some() && coded_id < num_msg {
            assert_eq!(
                data_id, coded_id,
                "systematic add_coded_resident requires data_id == coded_id"
            );
            return self.mark_systematic_resident(coded_id);
        }
        if let Some(existing) = self.manager.data_id_of_coded_vector(coded_id) {
            assert_eq!(
                existing, data_id,
                "coded_id {coded_id} already mapped to {existing}, cannot remap to {data_id}"
            );
        } else {
            self.manager.assign_data_id(coded_id, data_id);
        }
        self.manager.add_coded_vector(coded_id, data_id);
        self.feed_after_mapping(coded_id, data_id, false)
    }

    /// GF(2) XOR-combo ingest: `vector` is already the XOR of encoder symbols in `esis`.
    pub fn add_coded_combo(&mut self, esis: &[usize], vector: &[u8]) -> DecodeStatus {
        if esis.is_empty() {
            return self.decode_status();
        }
        if esis.len() == 1 {
            return self.add_coded_vector(esis[0], vector);
        }
        let data_id = self.alloc_data_id();
        self.manager.insert_data_vector(data_id, vector);
        self.add_coded_combo_ids(esis, data_id)
    }

    /// XOR-combo with payload already at `data_id`.
    pub fn add_coded_combo_ids(&mut self, esis: &[usize], data_id: usize) -> DecodeStatus {
        if esis.is_empty() {
            return self.decode_status();
        }
        if esis.len() == 1 {
            return self.add_coded_resident(esis[0], data_id);
        }
        let sysdec = self.received_msg_vectors.is_some();
        let num_source = self.manager.num_source();
        let num_total = self.params.num_total();
        let (neighbors, used) = {
            let degree_gen = self.solver.gen_degree_set_mut();
            crate::core::combo_degree::fold_combo_degree_set(
                degree_gen, esis, sysdec, num_source, num_total,
            )
        };
        if used == 0 {
            return self.decode_status();
        }
        self.solver
            .add_coded_with_degree(&mut self.manager, data_id, &neighbors);
        self.finish_if_decoded()
    }

    fn feed_after_mapping(
        &mut self,
        coded_id: usize,
        data_id: usize,
        copy_systematic: bool,
    ) -> DecodeStatus {
        let num_msg = self.manager.num_source();
        if coded_id < num_msg {
            // Systematic: mark received (and copy into the message slot when needed).
            // Fall through to the solver unless all-K is already complete — same as 2.1.
            if let Some(received_msg_vectors) = self.received_msg_vectors.as_mut() {
                if copy_systematic && data_id != coded_id {
                    self.manager.copy_to(data_id, coded_id);
                }
                received_msg_vectors[coded_id] = true;
                let num_received = received_msg_vectors.iter().filter(|&id| *id).count();
                if num_received == num_msg {
                    return DecodeStatus::Decoded;
                }
            } else {
                eprintln!(
                    "coded_id: {} is only supported for systematic decoding",
                    coded_id
                );
                return self.solver.status;
            }
        } else if coded_id < self.params.num_total() {
            eprintln!("coded_id: {} is for parity-check constraints", coded_id);
            return self.solver.status;
        }

        self.solver
            .add_coded_vector(&mut self.manager, coded_id, data_id);
        self.finish_if_decoded()
    }

    fn finish_if_decoded(&mut self) -> DecodeStatus {
        if self.solver.status == DecodeStatus::Decoded {
            if let Some(received_msg_vectors) = self.received_msg_vectors.as_mut() {
                let gen_degree_set = self.gen_degree_set.as_mut().unwrap();
                for (msg_id, received) in received_msg_vectors.iter_mut().enumerate() {
                    if *received {
                        continue;
                    }
                    let degree_set = (gen_degree_set)(msg_id);
                    let data_ids = degree_set
                        .iter()
                        .map(|&id| self.manager.data_id_of_variable_vector(id))
                        .collect::<Vec<_>>();
                    self.manager.ensure_zero_one(msg_id);
                    self.manager.add_to_vector_owned(data_ids, msg_id);
                    *received = true;
                }
            } else {
                self.manager.restore_for_ordinary();
            }
        }
        self.solver.status
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::traits::{CodeScheme, PrecodePair};
    use crate::types::{DecodingConfig, DegreeSetFn};

    #[derive(Clone)]
    struct DummySystematic {
        k: usize,
    }

    impl CodeScheme for DummySystematic {
        fn get_params(&self) -> CodeParams {
            CodeParams::new(self.k, self.k, 0, 0)
        }

        fn code_type(&self) -> CodeType {
            CodeType::Systematic
        }

        fn create_degree_set_fn(&self) -> DegreeSetFn {
            Box::new(|_| vec![0])
        }

        fn create_precode(&self) -> PrecodePair {
            (None, None)
        }

        fn decoding_config(&self) -> DecodingConfig {
            DecodingConfig::default()
        }
    }

    #[test]
    fn new_with_num_source_registers_systematic_padding_coded_ids() {
        let scheme = DummySystematic { k: 12 };
        let decoder = Decoder::new_with_num_source(&scheme, 10);
        assert_eq!(decoder.manager.num_source(), 10);
        assert!(decoder.manager.has_padding());
        assert!(decoder.manager.data_id_of_coded_vector(10).is_some());
        assert!(decoder.manager.data_id_of_coded_vector(11).is_some());
        assert!(decoder.manager.data_id_of_coded_vector(12).is_none());
    }

    #[test]
    fn new_without_num_source_has_no_padding_bootstrap() {
        let scheme = DummySystematic { k: 12 };
        let decoder = Decoder::new(&scheme);
        assert!(!decoder.manager.has_padding());
        assert!(decoder.manager.data_id_of_coded_vector(10).is_none());
    }

    /// Minimal operator with alias support for resident-ingest tests.
    struct MapOperator {
        store: std::collections::HashMap<usize, Vec<u8>>,
        len: usize,
    }

    impl MapOperator {
        fn new(len: usize) -> Self {
            Self {
                store: std::collections::HashMap::new(),
                len,
            }
        }
    }

    impl crate::traits::DataOperator for MapOperator {
        fn insert_vector(&mut self, src: &[u8], data_id: usize) {
            assert_eq!(src.len(), self.len);
            self.store.insert(data_id, src.to_vec());
        }

        fn get_vector(&self, data_id: usize) -> &[u8] {
            self.store
                .get(&data_id)
                .map(|v| v.as_slice())
                .unwrap_or_else(|| panic!("missing {data_id}"))
        }

        fn execute(&mut self, operation: &crate::types::Operation) {
            use crate::types::Operation::*;
            match operation {
                EnsureZeroOne { id } => self.ensure_zero_one(*id),
                EnsureZeroRange { start, end } => {
                    for id in *start..*end {
                        self.ensure_zero_one(id);
                    }
                }
                MoveTo { src_id, target_id } => self.move_to(*src_id, *target_id),
                CopyTo { src_id, target_id } => self.copy_to(*src_id, *target_id),
                Remove { id } => self.remove(*id),
                AddToVector { list_id, target_id } => {
                    self.add_to_vector(list_id, *target_id);
                }
                AddOneToVector { src_id, target_id } => {
                    self.add_one_to_vector(*src_id, *target_id);
                }
                InfoCodedVector { .. } => {}
                other => panic!("unsupported op in MapOperator test stub: {other:?}"),
            }
        }

        fn ensure_zero_one(&mut self, id: usize) {
            self.store.insert(id, vec![0u8; self.len]);
        }

        fn move_to(&mut self, src_id: usize, target_id: usize) {
            if src_id == target_id {
                return;
            }
            let v = self.store.remove(&src_id).expect("move src");
            self.store.insert(target_id, v);
        }

        fn copy_to(&mut self, src_id: usize, target_id: usize) {
            if src_id == target_id {
                return;
            }
            let v = self.get_vector(src_id).to_vec();
            self.store.insert(target_id, v);
        }

        fn remove(&mut self, id: usize) {
            self.store.remove(&id);
        }

        fn add_to_vector(&mut self, list_id: &[usize], target_id: usize) {
            self.ensure_zero_one(target_id);
            let mut acc = self.get_vector(target_id).to_vec();
            for &src in list_id {
                let s = self.get_vector(src);
                for (a, b) in acc.iter_mut().zip(s.iter()) {
                    *a ^= *b;
                }
            }
            self.store.insert(target_id, acc);
        }

        fn add_one_to_vector(&mut self, src_id: usize, target_id: usize) {
            self.add_to_vector(&[src_id], target_id);
        }

        fn alias_to(&mut self, src_id: usize, target_id: usize) -> bool {
            if src_id == target_id {
                return true;
            }
            let v = self.get_vector(src_id).to_vec();
            self.store.insert(target_id, v);
            true
        }
    }

    #[test]
    fn mark_systematic_resident_keeps_message_slot_after_solver_feed() {
        let scheme = DummySystematic { k: 3 };
        let mut op = MapOperator::new(4);
        op.insert_vector(&[1, 0, 0, 0], 0);
        op.insert_vector(&[0, 1, 0, 0], 1);
        op.insert_vector(&[0, 0, 1, 0], 2);
        let mut decoder = Decoder::new_with_operator_execute_only(&scheme, Box::new(op));
        assert_eq!(
            decoder.mark_systematic_resident(0),
            DecodeStatus::NotDecoded
        );
        // Peeling may move the solver scratch; message slot 0 must remain.
        assert_eq!(decoder.get_data_vector(0), &[1, 0, 0, 0]);
        assert_eq!(
            decoder.mark_systematic_resident(1),
            DecodeStatus::NotDecoded
        );
        assert_eq!(decoder.get_data_vector(0), &[1, 0, 0, 0]);
        assert_eq!(decoder.get_data_vector(1), &[0, 1, 0, 0]);
        assert_eq!(decoder.mark_systematic_resident(2), DecodeStatus::Decoded);
        assert_eq!(decoder.get_data_vector(0), &[1, 0, 0, 0]);
        assert_eq!(decoder.get_data_vector(2), &[0, 0, 1, 0]);
    }
}
