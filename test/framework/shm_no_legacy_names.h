// test/framework/shm_no_legacy_names.h — keep a test off upstream bwa's registry.
//
// A stage, and a load of an index that is not staged, also look for the index
// under the names older releases shared with upstream bwa (/bwactl). A test that
// compiles src/bwa_shm.cpp with private names includes this first, after
// bwa_shm.h, so that lookup finds nothing instead of reading the host's
// registry. shm_stage_test, which stages under old names, has its own.

#undef BWA_SHM_LEGACY_CTL_NAME
#undef BWA_SHM_LEGACY_IDX_PREFIX
#define BWA_SHM_LEGACY_CTL_NAME "/bwa3test-no-legacy"
#define BWA_SHM_LEGACY_IDX_PREFIX "/bwa3test-no-legacy-"
