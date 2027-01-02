function [component,params,record] = workflow_handoff(source,gas,root)
%WORKFLOW_HANDOFF Recheck the selected model and native file before reuse.
    if ~ismember(source.module,{'IsoFit','HeatFit'}) || ~ismember(source.status,{'completed','partial'})
        error('AIM:UnavailableFit','%s has no usable pure-component fit.',gas.name)
    end
    items = source.models;
    if iscell(items)
        items = [items{:}];
    end
    index = find(strcmp({items.name},gas.model));
    if ~isscalar(index) || ~strcmp(items(index).status,'completed') || ~isfield(items(index).files,'bliso')
        error('AIM:UnavailableFit','%s needs a completed %s fit with its .bliso export.',gas.name,gas.model)
    end
    item = items(index);
    if ~item.fit.mixpred.compatible
        error('AIM:IncompatibleModel','%s. %s',gas.name,item.fit.mixpred.reason)
    end
    file = item.files.bliso;
    if ~strcmp(file,[gas.model '.bliso'])
        error('AIM:SourceMismatch','Check the name of the %s parameter file.',gas.name)
    end
    component.name = gas.name;
    needs_feed = ~isempty(gas.feed_fraction);
    if needs_feed
        component.feed_fraction = gas.feed_fraction;
    end
    component.temperature_K = gas.temperature_K;
    component.pressure_unit = 'Pa';
    component.uptake_unit = 'mol/kg';
    component.file = ['aim-runs/' source.run_id '/' file];
    [record,params,thermal] = aim.api.inputs.mixture_component(component,root,gas.name,needs_feed);
    if ~strcmp(record.source_run,source.run_id) || ~strcmp(record.model,gas.model)
        error('AIM:SourceMismatch','The source summary and parameters do not match for %s.',gas.name)
    end
    if strcmp(source.module,'HeatFit')
        heat = item.fit.heat;
        if ~heat.available || any(~isfinite(thermal)) || thermal(2)~=gas.temperature_K || ...
                abs(thermal(1)-heat.dH)>8*eps(abs(heat.dH))
            error('AIM:SourceMismatch','Check signed dH and reference temperature for %s.',gas.name)
        end
    end
    params(8:9) = thermal;
end
