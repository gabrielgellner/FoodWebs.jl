# # Precompilation
# A workload over the calls most sessions start with, so that their first call does not compile:
# a generator, the structural properties, a bundled web and a small flow network.
PrecompileTools.@setup_workload begin
    tl84 = joinpath(pkgdir(@__MODULE__), "data", "cheddar", "tl84")
    PrecompileTools.@compile_workload begin
        web = niche_network(Random.Xoshiro(1), 20, 0.15)
        structural_properties(web)
        trophic_levels(web)
        fw = read_foodweb(tl84; name = "tl84")
        structural_properties(fw)
        net = FlowNetwork(
            ["CO2", "Phy", "Phy", "Zoo", "Phy", "Zoo"], ["Phy", "Zoo", "CO2", "CO2", "Out", "Out"],
            [100.0, 40.0, 30.0, 24.0, 30.0, 16.0];
            components = ["Phy", "Zoo"], externals = ["CO2", "Out"], respiration_externals = ["CO2"],
        )
        throughflow(net)
        finn_cycling_index(net)
    end
end
