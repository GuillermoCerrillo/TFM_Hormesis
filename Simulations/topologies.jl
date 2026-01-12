
cd(@__DIR__)

# "In total there are 3^(3×3) = 19683 possible network topologies."
# "However, not all of these were studied" --> Reduced to 5346 topologies.
# The removed topologies were the following:
# • Interaction matrices with not-null I22.
#	Total = 3^8 = 6561
# • Interaction matrices with null I21 and I23.
#	Sub-total = 3^6 = 729   (6561 - 729 = 5832)
# • Interaction matrices with null I13 and I23.
#	Sub-total = 3^6 = 729 (5832 - 729 = 5103)
# Expected Total = 3^8 - 2(3^6) = 6561 - 2*729 = 5103 
# Observed Total = 5346 (Difference = 243 == 3^5).
# While removing matrices form condition 2, some from condition 3 are also removed.
# If on condition 2 we specify that we DO NOT want to remove matrices where I13 = 0,
# then we only remove 486 matrices (2/3s of 3^6 and 2 times 3^5).

#-------------------------------------------------------------------------

using IterTools  # Package for generating Cartesian product

# Define the possible states
states = [-1, 0, 1]

# Generate all 3^9 combinations
combinations = collect(product(states, states, states, states, states, states, states, states, states))

# Write all valid combinations plus background enzymes
open("topologies_new.txt", "w") do file
    for combo in combinations
        # Apply the filtering conditions
        if combo[5] != 0           # I22 must be 0
            continue
        end
        if combo[4] == 0 && combo[6] == 0 && combo[3] != 0 # I21 and I23 not both 0
            continue
        end
        if combo[3] == 0 && combo[6] == 0  # I13 and I23 not both 0
            continue
        end

        # Determine columns
        col1 = (combo[1], combo[4], combo[7])
        col2 = (combo[2], combo[5], combo[8])
        col3 = (combo[3], combo[6], combo[9])

        # Initialize 3x6 background enzyme matrix as flat list of 18 zeros
        bg_enzymes = fill(0, 18)

        # Activators: Only modify (2,2) and (3,3) → indices 7 and 15 in flat array
        if !any(x -> x == 1, col2)
            bg_enzymes[5] = 1  # Activator at row 2, col 2
        end
        if !any(x -> x == 1, col3)
            bg_enzymes[9] = 1  # Activator at row 3, col 3
        end

        # Inhibitors: row offset is +3 rows (from row 4 to 6)
        # These map to indices 13, 14, 15 (row 4-6, col 1), 16, 17, 18
        if !any(x -> x == -1, col1)
            bg_enzymes[10] = -1  # Inhibitor at row 4, col 1
        end
        if !any(x -> x == -1, col2)
            bg_enzymes[14] = -1  # Inhibitor at row 5, col 2
        end
        if !any(x -> x == -1, col3)
            bg_enzymes[18] = -1  # Inhibitor at row 6, col 3 → index 18
        end

        # Output line: original 9 combo values + 18 bg enzyme values
        full_line = join(vcat(collect(combo), bg_enzymes), "\t")
        println(file, full_line)
    end
end