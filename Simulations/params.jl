using LatinHypercubeSampling, DelimitedFiles, Dates

cd("C:\\Users\\guill\\Documents\\Universidad\\MASTER\\TFM\\Guille\\generate_networks")

cols = 3 # 3 nodes (input, target, output)
rows = 9 # 3 nodes + 6 bg enzymes (3 act + 3 inh)
total = cols*rows # number of matrix elements
k_arrays = []
K_arrays = []
for i in 1:5000 # 5000 random sets
    # Generate random Latin Hypercubes with 27 sample points and 1 dimension.
	plan_k = randomLHC(total,1)
	plan_K = randomLHC(total,1)
    # Scale the Latin Hypercubes according to... IDK
	k = scaleLHC(plan_k,[(0.1,10)]) 
	K = scaleLHC(plan_K,[(0.01,100)])
	push!(k_arrays,k)
	push!(K_arrays,K)
end
writedlm("kinetic.txt",k_arrays)
writedlm("michaelis.txt",K_arrays)
