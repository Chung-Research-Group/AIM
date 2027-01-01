function [fit,theta] = run_heatfit(model,P,q,T,ref,models,values,weights,algorithm,multi,num_a)
%RUN_HEATFIT Pack the coefficient and heat settings for one HeatFit method.
    theta = [];
    if strcmp(model,'Virial')
        v = values{strcmp(models,'Virial')};
        [~,~,fit] = Virial_fitting(P,q,T,v(:,1),v(:,2),v(:,3),num_a, ...
            'Uniform','false',false,multi);
        return
    end
    take = ismember(models,aim.isotherm_models());
    options = zeros(8,nnz(take),3);
    loading = values(take);
    for k = 1:numel(loading)
        options(1:size(loading{k},1),k,:) = reshape(loading{k},[],1,3);
    end
    heat = values{strcmp(models,'Heat and multiplier')};
    options(7:8,1,:) = reshape(heat,2,1,3);
    [~,~,theta,~,fit] = Isotherm_fitting_diffT(model,P,q,T,ref, ...
        options(:,:,1),options(:,:,2),options(:,:,3),algorithm, ...
        weights,false,false,models(take),multi);
end
