function [rows,sections] = breaklab_settings(s)
%BREAKLAB_SETTINGS Map each scalar editor row to its existing solver input.
    sections = {'Feed gas','Gas components','Adsorption isotherms','Mass transfer', ...
        'Column geometry','Adsorbent properties','Thermal properties', ...
        'Initial conditions','Numerical settings'};
    flowUnits = {'m/s','SCCM'};
    % Section, label, field, index, unit and whether an energy balance is needed.
    rows = {
        'Feed gas'             'Feed temperature'         'FeedGas' 1 'K'        false
        'Feed gas'             'Feed flow'                'FeedGas' 5 flowUnits{1+s.FeedFlowType} false
        'Feed gas'             'Viscosity'                'FeedGas' 6 'Pa s'     false
        'Feed gas'             'Molecular diffusivity'    'FeedGas' 7 'm²/s'     false
        'Feed gas'             'Gas heat capacity'        'FeedGas' 3 'J/mol/K'  true
        'Feed gas'             'Gas conductivity'         'FeedGas' 4 'W/m/K'    true
        'Column geometry'      'Adsorption pressure'      'ColBed'  1 'Pa'       false
        'Column geometry'      'Length'                   'ColBed'  2 'm'        false
        'Column geometry'      'Inner diameter'           'ColBed'  3 'm'        false
        'Column geometry'      'Outer diameter'           'ColBed' 16 'm'        true
        'Adsorbent properties' 'Bulk density'             'ColBed'  6 'kg/m³'    false
        'Adsorbent properties' 'Particle diameter'        'ColBed'  7 'm'        false
        'Adsorbent properties' 'Bed porosity'             'ColBed'  9 '1'        false
        'Adsorbent properties' 'Particle porosity'        'ColBed' 10 '1'        false
        'Adsorbent properties' 'Solid heat capacity'      'ColBed' 11 'J/kg/K'   true
        'Thermal properties'   'Wall temperature'         'ColBed'  4 'K'        true
        'Thermal properties'   'Inside heat transfer'     'ColBed' 12 'W/m²/K'   true
        'Thermal properties'   'Wall conductivity'        'ColBed' 13 'W/m/K'    true
        'Thermal properties'   'Wall density'             'ColBed' 14 'kg/m³'    true
        'Thermal properties'   'Wall heat capacity'       'ColBed' 15 'J/kg/K'   true
        'Thermal properties'   'Outside heat transfer'    'ColBed' 17 'W/m²/K'   true
        'Thermal properties'   'Ambient temperature'      'ColBed' 18 'K'        true
        'Numerical settings'   'Column nodes'             'NumPar'  1 'nodes'    false
        'Numerical settings'   'Simulation time'          'NumPar'  2 's'        false
        'Numerical settings'   'Absolute tolerance'       'NumPar'  3 '1'        false
        'Numerical settings'   'Relative tolerance'       'NumPar'  4 '1'        false
    };
    if ~s.CalcMode
        rows(cell2mat(rows(:,6)),:) = [];
    end
end
