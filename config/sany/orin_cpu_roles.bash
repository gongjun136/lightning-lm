# Source before run_sany_lidar_loc.sh on the inspected 12-core AGX Orin.
# The process starts with the full mask; C++ narrows background threads before
# initialization and explicitly assigns only the three critical role threads.
if [[ "${LIGHTNING_LM_ORIN_DUAL_CORE:-0}" == 1 ]]; then
  export LIGHTNING_LM_CPU_AFFINITY=10-11 LIGHTNING_LM_BACKGROUND_CPUS=11
  export LIGHTNING_LM_LIO_THREADS=1 LIGHTNING_LM_NDT_THREADS="${LIGHTNING_LM_NDT_THREADS:-2}"
  export LIGHTNING_LM_LIO_MATCH_THREADS="${LIGHTNING_LM_LIO_MATCH_THREADS:-2}"
  export OMP_NUM_THREADS=1 OMP_DYNAMIC=false OPENBLAS_NUM_THREADS=1
else
  export LIGHTNING_LM_CPU_AFFINITY=0-11 LIGHTNING_LM_BACKGROUND_CPUS=0-9
fi
export LIGHTNING_LM_SENSOR_CPUS=10
export LIGHTNING_LM_OUTPUT_CPUS=11
export LIGHTNING_LM_EXECUTOR_CPUS=11
export LIGHTNING_LM_SOLID_CPU_AFFINITY=0-9
# Avoid idle OpenMP teams consuming CPU while the sensor thread waits on them.
export OMP_WAIT_POLICY=PASSIVE
export OMP_PROC_BIND=false
