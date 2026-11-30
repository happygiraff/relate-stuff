relate masking standard info:

run biallelic_single_sim stdpopsim
run biallelic only on it
hide snps, can make multiple files in loop
run relate on loop

the sims are biallelic from running biallelic single_sim
N = 20K
mutation rate = 1.29e-08 (from stdpopsim)
seed = 1


masking stuff:
mask_percent = 10 percent
bins = 25

run_relate_masked runs a single masked file
run_all_masked runs all the masked files

### Example runs
# all CEU50, 10% masked, 25 bins (any masking seed)
./run_all_masked.sh "*CEU50_*10.00percent_25bins*"

# all CEU50, any percentage
./run_all_masked.sh "*CEU50_*"

# all 10% masked, any sample size
./run_all_masked.sh "*10.00percent*"

# masking seeds 42 to 45 only
./run_all_masked.sh "*CEU50_*10.00percent_25bins_seed4[2-5]"

# everything
./run_all_masked.sh