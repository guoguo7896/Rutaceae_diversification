# Run CLaDS (Cladogenetic and Anagenetic Diversification Shifts) analysis
# using the PANDA Julia package
# Input: dated phylogenetic tree without outgroup
# Sampling fraction: f = 764/2207 = 0.346171273221567

# Run CLaDS inference in Julia

using PANDA 
using Serialization
my_tree = load_tree("path/modified_tree_with_map.tre")
output = infer_ClaDS(my_tree, print_state = 100, f = 0.346)

open("Rutaceae_CLaDS_out.jls", "w") do io
         serialize(io, output)
     end

# Export results for use in R
save_ClaDS_in_R(output, "Rutaceae_CLaDS_out.Rdata")
 
# Plot phylogram with diversification rates mapped onto branches
plot_CladsOutput(output, options = "type = 'fan'")

# Plot Diversity Through Time (DTT) - dark line: LTT; thin line: MCMC samples; bold: 95% CI; dashed: mean
plot_CladsOutput(output, method = "DTT")

# Plot Mean Rate Through Time (RTT) - thin line: MCMC samples; bold: 95% CI; dashed: mean
plot_CladsOutput(output, method = "RTT") 