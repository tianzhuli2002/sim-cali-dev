#ifndef SIM_CALI_BENHANCED_SPARSE_AGGREGATOR_H
#define SIM_CALI_BENHANCED_SPARSE_AGGREGATOR_H

// Aggregate one b-enhanced diagnostic parent into compact ROOT arrays.
// The function is intentionally a narrow ROOT/THnSparse helper rather than a
// general event-processing interface.  It returns zero on success and throws
// a ROOT/C++ exception with the input and parent context on validation errors.
int AggregateBEnhancedSparse(const char* input_path,
                             const char* output_path,
                             const char* parent_kind,
                             const char* pt_edges_csv,
                             const char* source_role,
                             const char* provenance_json,
                             bool full_scan);

#endif
