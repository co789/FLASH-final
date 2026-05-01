#!/bin/bash
# 100M e- at 77 MeV — 5 batches of 20 parallel simulations
# USAGE:
#   tmux new-session -s sim_77MeV_electron
#   bash run_77MeV_electron.sh

cd /shared/storage/physnp/co789/NucTech
export PATH="/opt/york/easybuild/software/ROOT/6.34.04-ubuntu24.04-x86_64/bin:$PATH"

PARTICLE="e-"
ENERGY="77"
LABEL="77MeV_electron"

# Dedicated directories for this script — safe to run alongside other scripts
WORKDIR="work_${LABEL}"        # beam*.mac and log files go here
OUTDIR="build/${LABEL}"        # out*.root and batch*.root files go here

# Create directories if they don't exist
mkdir -p "$WORKDIR"
mkdir -p "$OUTDIR"

echo "=========================================="
echo "Particle: $PARTICLE @ ${ENERGY} MeV"
echo "Total: 100 million particles (5 × 20 × 1M)"
echo "Output: ${OUTDIR}/final_100M_${LABEL}.root"
echo "Work dir: ${WORKDIR}/"
echo "Started at: $(date)"
echo "=========================================="

for batch in {1..5}; do
    echo ""
    echo "======== BATCH $batch / 5 ========"
    batch_start_time=$(date +%s)
    echo "Starting at: $(date)"

    echo "Cleaning up previous batch output files..."
    rm -f ${OUTDIR}/out*.root

    seed_start=$(( (batch - 1) * 20 + 1 ))
    seed_end=$(( batch * 20 ))
    echo "Seeds for this batch: $seed_start to $seed_end"

    echo "Generating beam*.mac files with seeds $seed_start-$seed_end..."
    for i in {1..20}; do
        seed=$(( seed_start + i - 1 ))
        cat > ${WORKDIR}/beam${i}.mac <<EOF
/random/setSeeds $seed 0

/run/initialize

/gps/pos/type Point
/gps/pos/centre 0. 0. -1. m
/gps/direction 0. 0. 1.

/gps/particle $PARTICLE
/gps/ene/mono $ENERGY MeV
/run/beamOn 1000000
EOF
    done
    echo "✓ Beam files generated"

    echo "Launching 20 simulations in parallel..."
    declare -A pids
    for i in {1..20}; do
        ./build/nucTech ${WORKDIR}/beam${i}.mac ${OUTDIR}/out${i}.root > ${WORKDIR}/output_run${i}_${LABEL}.log 2>&1 &
        pids[$i]=$!
        echo "  Started sim $i (PID ${pids[$i]})"
    done

    echo "Waiting for all 20 simulations to finish..."
    any_failed=false
    for i in {1..20}; do
        wait ${pids[$i]}
        status=$?
        if [ $status -ne 0 ]; then
            echo "WARNING: Sim $i (PID ${pids[$i]}) exited with status $status — check ${WORKDIR}/output_run${i}_${LABEL}.log"
            any_failed=true
        else
            echo "  ✓ Sim $i finished successfully"
        fi
    done

    if [ "$any_failed" = true ]; then
        echo "WARNING: One or more simulations in batch $batch failed. Review logs before continuing."
    fi

    echo "Checking logs for runtime errors..."
    for i in {1..20}; do
        LOG="${WORKDIR}/output_run${i}_${LABEL}.log"
        if grep -q -i "error\|killed\|terminated\|segfault" "$LOG"; then
            echo "  WARNING: Sim $i log contains error keywords — check $LOG"
        fi
    done

    echo "✓ All simulations complete for batch $batch"
    echo "Batch $batch simulations finished at: $(date)"

    echo "Merging batch $batch results at $(date)..."
    hadd -f ${OUTDIR}/batch_${batch}_${LABEL}.root \
        ${OUTDIR}/out1.root  ${OUTDIR}/out2.root  ${OUTDIR}/out3.root  ${OUTDIR}/out4.root  ${OUTDIR}/out5.root \
        ${OUTDIR}/out6.root  ${OUTDIR}/out7.root  ${OUTDIR}/out8.root  ${OUTDIR}/out9.root  ${OUTDIR}/out10.root \
        ${OUTDIR}/out11.root ${OUTDIR}/out12.root ${OUTDIR}/out13.root ${OUTDIR}/out14.root ${OUTDIR}/out15.root \
        ${OUTDIR}/out16.root ${OUTDIR}/out17.root ${OUTDIR}/out18.root ${OUTDIR}/out19.root ${OUTDIR}/out20.root

    if [ $? -ne 0 ]; then
        echo "ERROR: hadd failed for batch $batch! Stopping."
        exit 1
    fi

    merged_size=$(stat -c%s ${OUTDIR}/batch_${batch}_${LABEL}.root 2>/dev/null || echo 0)
    echo "✓ Batch $batch merged successfully ($(numfmt --to=iec $merged_size) at $(date))"

    echo "Cleaning up individual output files..."
    rm -f ${OUTDIR}/out{1..20}.root

    batch_end_time=$(date +%s)
    batch_elapsed=$((batch_end_time - batch_start_time))
    batch_hours=$((batch_elapsed / 3600))
    batch_mins=$(((batch_elapsed % 3600) / 60))
    echo "Batch $batch completed in ${batch_hours}h ${batch_mins}m"
    echo ""
done

echo "========================================"
echo "All 5 batches complete! Combining..."
echo "========================================"

hadd -f ${OUTDIR}/final_100M_${LABEL}.root ${OUTDIR}/batch_*_${LABEL}.root

if [ $? -ne 0 ]; then
    echo "ERROR: Final hadd failed!"
    exit 1
fi

echo "Done!"
ls -lh ${OUTDIR}/final_100M_${LABEL}.root

echo ""
echo "Summary:"
echo "  Final file:  ${OUTDIR}/final_100M_${LABEL}.root"
echo "  Batch files: ${OUTDIR}/batch_*_${LABEL}.root"
echo "  Log files:   ${WORKDIR}/output_run*_${LABEL}.log"
echo "  Total simulations: 100 (seeds 1-100)"
echo "  Finished at: $(date)"
echo ""
