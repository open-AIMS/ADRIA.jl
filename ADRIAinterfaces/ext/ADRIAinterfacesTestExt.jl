module ADRIAinterfacesTestExt

using ADRIAinterfaces
using ADRIAinterfaces: Submodel, contract_results, submodel_name
using Test

function ADRIAinterfaces.test_contract(sm::Submodel; kwargs...)::Nothing
    results = contract_results(sm; kwargs...)
    @testset "contract: $(submodel_name(sm))" begin
        for r in results
            @testset "$(r.id)" begin
                if !r.passed
                    @error "contract check $(r.id) failed: $(r.message)"
                elseif !isempty(r.message)
                    @info "contract check $(r.id): $(r.message)"
                end
                @test r.passed
            end
        end
    end
    return nothing
end

end
