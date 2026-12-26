
%hardcoded settings for now
model_name = 'Immune Oncology Model';
start_time = 0.0; % solution start time [days]
time_step = 0.01; % solution output interval [days] (0.01 days ~ 15 mins)
end_time = 400; % solution end time [days]


%% Immune Oncology Model
% Script for setting up and running the immune oncology model in simbiology

%% Add use-defined units into both Simbiology and Symbolic libraries
% Add 'cell' unit to SimBiology and Symbolic Toolboxes
if (isempty(sbioshowunits('cell')))
    cell_unit = sbiounit('cell','molecule');
    sbioaddtolibrary(cell_unit);
end
% Symbolic Unit
u = symunit;
try u.cell;
catch
    newUnit('cell',u.molecule);
end

% Add 'meter_mercury' unit so 'millimeter_mercury' (milli prefix) resolves
if (isempty(sbioshowunits('meter_mercury')))
    mmHg_base = sbiounit('meter_mercury','molecule');
    sbioaddtolibrary(mmHg_base);
end

% Add 'mU' unit to SimBiology and Symbolic Toolboxes
mU_unit = sbiounit('mU','mole/liter');
sbioaddtolibrary(mU_unit);
% Symbolic Unit
u = symunit;
try u.mU;
catch
    newUnit('mU',u.molarity);
end


%% Setup Parameters
% Setup Parameters using hybrid YAML+Legacy approach (includes calculated parameters)
params_in = parameters_PDAC;
params_out = load_parameters(params_in); %to check names

%% Create the SimBiology Model
% Model Settings
model_name = 'Immune Oncology Model';
start_time = 0.0; % [days]
time_step = 0.1; % [days] 0.01 days ~ 15 mins
end_time = 3; % [days] %changed for testing
absolute_tolerance = 1e-9;
relative_tolerance = 1e-6;
% solver = 'ode15s';
solver = 'sundials';
% Model Object
time = start_time:time_step:end_time;


steps = {
    'params_in = parameters_PDAC;'
    'params_out = load_parameters(params_in);'
    'model = simbio_init(model_name, time, solver, absolute_tolerance, relative_tolerance, params_out);'
    };

model = simbio_init(model_name,time,solver,absolute_tolerance,relative_tolerance,params_out);
% Maximal simulation time
config = getconfigset(model);
set(config, 'MaximumWallClock', 120);
% set(config, 'MaximumNumberOfLogs', 1)
set(config.SolverOptions, 'AbsoluteToleranceScaling', false);

%% Add Modules to the Model
% Cancer Modules
% Initial amount is a placeholder; set_baseline_populations sets actual value from density priors

%Cancer Name = mKRAS mutation (assuming only one clone per tumor) 
ordered_names = ["G12D", "G12V", "G12R", "G12C", "G12A", "G13D"];
which_mutation = "C12D";
test_name_cancer = 'C1'; %can change later if needed


model = cancer_module(model, test_name_cancer, params_out,1,'Gompertzian');
model = cancer_module(model,'C2',params_out,0); % chemotherapy-resistant clone
% T cell Modules
model = Treg_module(model,params_out, ordered_names); %changed to accept multiple antigens
model = Teff_module(model,params_out,{test_name_cancer}, ordered_names); %changed to accept multiple antigens
% APC Module
model = APC_module(model, params_out);
% Antigen Modules
% Add Antigen and Epitope

%Following Yogurtcu et. al 2026 - Model-Informed Assessment of Component Contribution and Acquired Resistance in a DNAJB1::PRKACA Peptide Vaccine Combination for Fibrolamellar Carcinoma
%The below section has been adjusted to include whole protein and SLP as simultaneously present and interacting antigens
%There are then 2 pools of antigen with ultimately different fates:
%mKRAS Pool: Whole Protein and SLP, with conversion from former to latter
%Conversion between them is included, with rate constants tbd. 
%Other TAAs: Prime other TCells that still have antitumor activity. 


%creating antigen IDs for each of the 6 mKRAS-VAX Ags
%order is G12D, G12V, G12R, G12C, G12A, G13D
antigenCP = create_antigen({test_name_cancer},[5.4e-13],'antigenID',0);
antigenG12D = create_antigen({test_name_cancer},[5.4e-13],'antigenID',1); 
antigenG12V = create_antigen({test_name_cancer},[5.4e-13],'antigenID',1);
antigenG12R = create_antigen({test_name_cancer},[5.4e-13],'antigenID',1);
antigenG12C = create_antigen({test_name_cancer},[5.4e-13],'antigenID',1);
antigenG12A = create_antigen({test_name_cancer},[5.4e-13],'antigenID',1);
antigenG13D = create_antigen({test_name_cancer},[5.4e-13],'antigenID',1);
antigenWholemKRAS = create_antigen({test_name_cancer},[5.4e-13],'antigenID',1);

%running antigen module on all above (needs to be vectorized later)
model = antigen_module(model,'1',params_out,'antigenG12D', antigenG12D);
model = antigen_module(model,'1',params_out,'antigenG12V', antigenG12V);
model = antigen_module(model,'1',params_out,'antigenG12R', antigenG12R);
model = antigen_module(model,'1',params_out,'antigenG12C', antigenG12C);
model = antigen_module(model,'1',params_out,'antigenG12A', antigenG12A);
model = antigen_module(model,'1',params_out,'antigenG13D', antigenG13D);
model = antigen_module(model,'1',params_out,'antigenWholemKRAS', antigenWholemKRAS);




% PK Modules
params_aPD1    = pk_parameters('nivolumab');
model = pk_module(model,'aPD1',params_aPD1);
% Checkpoint Modules
model = checkpoint_module(model,params_out,'CD8',test_name_cancer);
%model = checkpoint_module(model,params_out,'CD8','C2');
model = checkpoint_module(model,params_out,'CD8','APC');

% QSPIO-HCC Modules
model = Th_module(model,params_out);
model = cytokine_tcell_module(model, params_out);  % Centralized T-cell cytokine reactions (IL2, IFNg, TGFb)
model = MDSC_module(model,params_out,{test_name_cancer});
model = macrophage_module(model,params_out,{test_name_cancer});
% Fibroblast Module
model = fibroblast_module_enhanced(model,params_out);

%mKRAS-VAX Module
model = mkras_vax_module(model, params_out);

% Aggregate observables (derived totals for cal-target denominators).
% Must run after all species-adding modules so nucleated_total_T can
% reference every V_T cell species defined above.
model = aggregate_observables_module(model);

%viewing reactions
rxns = model.Reactions;
reactionTable = table( ...
    {rxns.Name}', ...
    {rxns.Reaction}', ...
    string({rxns.Notes})', ...
    'VariableNames', {'Name', 'Reaction', 'Notes'});
disp(reactionTable)

model.Species;

p = sbioselect(model, 'Type', 'parameter', 'Name', 'H_APC_Treg');
doses = getdose(model);
variants = getvariant(model);

[components, usageTable] = findUsages(p, doses, variants);
disp(usageTable)

%test below is to check if there are any non-terminated lines
root = pwd;   % or an absolute path
files = dir(fullfile(root, '**', '*.m'));
assert(~isempty(files), 'No .m files found under %s (current folder: %s)', root, pwd);
fprintf('Scanning %d files...\n', numel(files));

for k = 1:numel(files)
    f = fullfile(files(k).folder, files(k).name);
    msgs = checkcode(f, '-id');
    hits = msgs(strcmp({msgs.id}, 'NOPRT'));
    for h = hits'
        % clickable link that jumps to the line
        fprintf('<a href="matlab: opentoline(''%s'',%d)">%s:%d</a>\n', f, h.line, files(k).name, h.line);
    end
end
fprintf('Done.\n');



%% Baseline Populations
% Note: set_baseline_populations() is called in initial_conditions() after
% variant parameters are applied. This ensures IC fraction parameters from
% priors/variants are used correctly.
