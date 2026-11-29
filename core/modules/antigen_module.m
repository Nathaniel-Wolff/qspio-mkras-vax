% Antigen Module
%
% Models antigen presentation on APCs
%
% Requirements: cancer_module, Tcell_module and APC_module
%
% Inputs: model   -- SimBiology model object with four compartments
%         ID      -- T cell-antigen ID number [must be unique]
%         params  -- object containing model parameter Values, Units, and Notes:
%                    - N_MHC--number of types of MHC molecules
%                    - MHC_T--total amount of MHC per area
%                    - kin--rate of MHC internalization
%                    - kout--rate of MHC externalization
%                    - V_e--endosomal volume
%                    - A_e--endosomal surface area
%                    - A_s--APC surface area
%                    - k_up--rate of antigen uptake by APCs
%                    - k_xP_deg--rate of extracellular antigen degradation
%                    - k_P_process--rate of endosomal ag conversion to
%                    epitope
%                    - k_P_deg--rate of endosomal antigen degradation
%                    - k_p_deg--rate of endosomal epitope degradation
%                    - k_on--rate of antigen_MHC binding
%                    - p_50--epitope concentration for half-maximal T cell activation
%         name    -- name of the antigen (need to predefine in model calling script)
%
%         antigen -- antigen structure
%
% Outputs: model -- SimBiology model object with new antigen module


function model = antigen_module(model,ID,params,name, antigen)

%this is a debugging line
fprintf(['Internally in AG module - This is ID:' ID])

% Names
antigen_name = ['P' ID]; %doesn't refer to whole protein but each of the 6 antigens
epitope_name = ['p' ID];
Tcell_name = ['T' ID];

% Get Number of T Cell Clones
nTcells = howManyClones(model);

% Add MHCs on First Call
N_MHC = params.N_MHC.Value;
if (length(model.Compartment)<5) % there should be 4 compartments before this module is added
    first_call = true;
else
    first_call = false;
end
if (first_call)
    % Add Endosomal And Surface Compartments
    comp = addcompartment(model,'V_e',params.V_e.Value,'CapacityUnits',params.V_e.Units);
        set(comp,'Notes','APC endosomal compartment');
        comp.UserData.Source = params.V_e.Notes;
        comp.UserData.derivedFrom = params.V_e.derivedFrom;
    comp = addcompartment(model,'A_e',params.A_e.Value,'CapacityUnits',params.A_e.Units);
        set(comp,'Notes','APC endosomal surface compartment');
        comp.UserData.Source = params.A_e.Notes;
        comp.UserData.derivedFrom = params.A_e.derivedFrom;
    comp = addcompartment(model,'A_s',params.A_s.Value,'CapacityUnits',params.A_s.Units);
        set(comp,'Notes','APC surface compartment');
        comp.UserData.Source = params.A_s.Notes;
        comp.UserData.derivedFrom = params.A_s.derivedFrom;

    % Add Translocation Rates
    kin = addparameter(model,'kin',params.kin.Value,'ValueUnits',params.kin.Units, 'Notes', 'Rate of MHC internalization ');
    kin.UserData.Source = params.kin.Notes;
        kin.UserData.derivedFrom = params.kin.derivedFrom;
    kout = addparameter(model,'kout',params.kout.Value,'ValueUnits',params.kout.Units, 'Notes', 'Rate of MHC externalization ');
    kout.UserData.Source = params.kout.Notes;
        kout.UserData.derivedFrom = params.kout.derivedFrom;

    % Add MHCs
    for i = 1:N_MHC
        model = MHC_module(model,i,params.MHC_T);
    end
end

%was P before
%Update - Pf now refers to concentration of unprocessed antigen in the LN
Pf = addspecies(model.Compartment(3),sprintf('%s_Pf', name),1e-18,'InitialAmountUnits','molarity', 'Notes', sprintf('Concentration of free antigen %s in the LN compartment', name))

%was P before
%Update - Pe now refers to concentration of unprocessed antigen in endosomes
Pe = addspecies(model.Compartment(5),sprintf('%s_Pe', name),1e-18,'InitialAmountUnits','molarity', 'Notes', sprintf('Concentration of unprocessed antigen %s in the APC endosomes', name))  

%Was p before
%Note - epitope refers to processed antigen (from the whole mKRAS Pool) 
p = addspecies(model.Compartment(5), sprintf('Epitope_%s', name), 1e-18,'InitialAmountUnits','molarity', 'Notes', sprintf('Concentration of epitope%d in the APC endosomes', name))

% Add Parameters
k_up = addparameter(model,'k_up',params.k_up.Value,'ValueUnits',params.k_up.Units, 'Notes', 'Rate of antigen uptake by APCs ');
k_up.UserData.Source = params.k_up.Notes;
    k_up.UserData.derivedFrom = params.k_up.derivedFrom;

%The following lines refer to complete degradation of antigen.
k_xP_deg = addparameter(model,'k_xP_deg', params.k_xP_deg.Value,'ValueUnits',params.k_xP_deg.Units, 'Notes', 'Rate of extracellular antigen degradation ');
k_xP_deg.UserData.Source = params.k_xP_deg.Notes;
    k_xP_deg.UserData.derivedFrom = params.k_xP_deg.derivedFrom;
k_P_deg = addparameter(model,'k_P_deg',params.k_P_deg.Value,'ValueUnits',params.k_P_deg.Units, 'Notes', 'Rate of endosomal antigen degradation ');
k_P_deg.UserData.Source = params.k_P_deg.Notes;
    k_P_deg.UserData.derivedFrom = params.k_P_deg.derivedFrom;
k_p_deg = addparameter(model,'k_p_deg',params.k_p_deg.Value,'ValueUnits',params.k_p_deg.Units, 'Notes', 'Rate of endosomal epitope degradation ');
k_p_deg.UserData.Source = params.k_p_deg.Notes;
    k_p_deg.UserData.derivedFrom = params.k_p_deg.derivedFrom;

%The following lines refer to processing of antigen in the endosomal compartment.
k_P_process = addparameter(model,['k_P_process_' name], params.k_P_process.Value,'ValueUnits',params.k_P_process.Units, 'Notes', 'Rate of endosomal antigen processing ');
k_P_process.UserData.Source = params.k_P_process.Notes;
    k_P_process.UserData.derivedFrom = params.k_P_process.derivedFrom;

k_on = addparameter(model,'k_on',params.k_on.Value,'ValueUnits',params.k_on.Units, 'Notes', 'Rate of antigen-MHC binding ');
k_on.UserData.Source = params.k_on.Notes;
    k_on.UserData.derivedFrom = params.k_on.derivedFrom;
for i = 1:N_MHC
    k_d = addparameter(model,['k_' name '_d' num2str(i)],antigen.kd(i).Value,'ValueUnits',antigen.kd(i).Units, 'Notes', 'Antigen-MHC dissociation constant');
    k_d.UserData.Source = antigen.kd(i).Notes;
end

%corrected
p_50 = addparameter(model,['epitope_' name '_50'],params.p_50.Value,'ValueUnits',params.p_50.Units, 'Notes', ['Epitope (' name ')concentration for half-maximal T cell activation']);
p_50.UserData.Source = params.p_50.Notes;
p_50.UserData.derivedFrom = params.p_50.derivedFrom;

%antigen_rate now accepts name as a parameter for naming
k_dep = antigen_rate(model,ID,antigen.cancers,antigen.concentration,nTcells, name);

% Add Reactions
% Antigen
% Antigen Source

%Note: The below reaction will be adjusted to account for differences in
%processing/priming efficiency depending on the nature of the antigen
%ie, whole protein from dying cancer cell lysate vs. SLPs
%See Rosalia et. Al 2013​ for details

%Note: in both mkras-vax and gvax, the compartments are named: 
% V_C (Central Compartment)
% V_P (Peripheral Compartment)
% V_T (Tumor Compartment)
% V_LN (axillary Lymph node compartment)
% V_e (APC endosomal compartment)
% A_e (APC endosomal surface compartment) 
% A_s (APC surface compartment) 
% V_ID (Intradermal injection site compartment)
% syn_T1_C1 (synapse compartment between T1 and C1)

%free ag: sprintf('%s_Pf', name)
%free ag endosomal: sprintf('%s_Pe', name)

%Antigen Deposition from Dying Cancer Cells
%this required correction in the naming scheme 
reaction = addreaction(model,sprintf('null -> V_T.%s_Pf', name));
    set(reaction,'ReactionRate',k_dep);
    set(reaction,'Notes','Antigen deposition from dying cancer cells');

% Free Antigen Degradation
reaction = addreaction(model,sprintf('V_T.%s_Pf -> null', name));
    set(reaction,'ReactionRate','k_xP_deg*V_T.P*V_T');
    set(reaction,'Notes','Free antigen degradation');

% Antigen Uptake by mAPCs
% Needed correction in the naming scheme
reaction = addreaction(model,sprintf('V_T.%s_Pf -> null', name));
    set(reaction,'ReactionRate','k_up*APC_total_T*V_T.P*V_T');
    set(reaction,'Notes','Antigen uptake by all DC subtypes (cDC1+cDC2)');

%Antigen uptake by mature APCs
% Needed correction in the naming scheme
reaction = addreaction(model,sprintf('null -> V_e.%s_Pe', name));
    set(reaction,'ReactionRate','k_up*cell*V_T.P*V_e');
    set(reaction,'Notes','Antigen uptake by mature antigen presenting cells');

% Antigen Processing into epitope in APC Endosomes (added 11/20/2026)
% Rate constants not yet included, will need to be
reaction = addreaction(model,sprintf('V_e.%s_Pe -> V_e.Epitope_%s', name, name));
    set(reaction,'ReactionRate','k_P_process*V_e.P*V_e');
    set(reaction,'Notes','Antigen processing into epitope in APC endosomes');

% Antigen Degradation in APC Endosomes (appears to have been processing before)
reaction = addreaction(model,sprintf('V_e.%s_Pe -> null', name));
    set(reaction,'ReactionRate','k_P_deg*V_e.P*V_e');
    set(reaction,'Notes','Antigen degradation in APC endosomes');
    
% Epitope Degradation in APC Endosomes
reaction = addreaction(model,sprintf('V_e.Epitope_%s -> null', name));
    set(reaction,'ReactionRate','k_p_deg*V_e.p*V_e');
    set(reaction,'Notes','Epitope degradation in APC endosomes');
% MHC-Epitope Complexes
for i = 1:N_MHC
    Mp_e = addspecies(model.Compartment(6),'Mp',1e-6,'InitialAmountUnits',params.MHC_T.Units, 'Notes', 'Antigen-MHC complex');
    Mp_s = addspecies(model.Compartment(7),'Mp',1e-6,'InitialAmountUnits',params.MHC_T.Units, 'Notes', 'Antigen-MHC complex');
    
    % Epitope Binding in Endosome
    reaction = addreaction(model, sprintf('V_e.Epitope_%s + A_e.M%s -> A_e.Mp', name, num2str(i))  ); %first string correction
        set(reaction,'ReactionRate',sprintf('k_on*V_e.p*A_e.M%d *A_e', i));
        set(reaction,'Notes','Antigen-MHC binding in endosome');
    
    % Epitope Unbinding in Endosome
    reaction = addreaction(model,sprintf('A_e.Mp -> V_e.Epitope_%s + A_e.M%s', name, num2str(i)));
        set(reaction,'ReactionRate',['k_' antigen_name '_d' num2str(i) '*k_on*A_e.Mp*A_e']);
        set(reaction,'Notes','Antigen-MHC unbinding in endosome');
    
    % Unbinding on APC Surface
    reaction = addreaction(model,sprintf('A_s.Mp -> A_s.M%s', num2str(i)));
        set(reaction,'ReactionRate',['k_' antigen_name '_d' num2str(i) '*k_on*A_s.Mp*A_s']);
        set(reaction,'Notes','Antigen-MHC unbinding on APC surface');
    
    % Antigen-MHC Translocation
    reaction = addreaction(model,'A_e.Mp -> A_s.Mp');
        set(reaction,'ReactionRate','kout*A_e.Mp*A_e');
        set(reaction,'Notes','Antigen-MHC translocation');
    rename(Mp_e, sprintf('M%s_epitope_%s', num2str(i), name));
    rename(Mp_s, sprintf('M%s_epitope_%s',num2str(i), name));
end

% Determine if checkpoint sizes have been defined
first_call = true;
try % see if synapse exist
    parameter = addparameter(model,'A_syn' ,params.A_syn.Value ,'ValueUnits',params.A_syn.Units, 'Notes', 'Surface area of the synapse ');
    parameter.UserData.Source = params.A_syn.Notes;
    parameter.UserData.derivedFrom = params.A_syn.derivedFrom;
catch
    first_call = false;
    % A_syn already added by another module - this is expected
end
if first_call
% Add surface areas
parameter = addparameter(model,'A_Tcell' ,params.A_Tcell.Value ,'ValueUnits',params.A_Tcell.Units, 'Notes', 'Surface area of the T cell ');
parameter.UserData.Source = params.A_Tcell.Notes;
    parameter.UserData.derivedFrom = params.A_Tcell.derivedFrom;
parameter = addparameter(model,'A_cell' ,params.A_cell.Value ,'ValueUnits',params.A_cell.Units, 'Notes', 'Surface area of the Cancer cell ');
parameter.UserData.Source = params.A_cell.Notes;
    parameter.UserData.derivedFrom = params.A_cell.derivedFrom;
parameter = addparameter(model,'A_APC' ,params.A_APC.Value ,'ValueUnits',params.A_APC.Units, 'Notes', 'Surface area of the APC ');
parameter.UserData.Source = params.A_APC.Notes;
    parameter.UserData.derivedFrom = params.A_APC.derivedFrom;
end

% Update Hill Function for Antigens
% if ID == '0'
%     % Adds TCR kinetic proofreading to the model for Treg
%     model = TCR_KPR_module(model,ID,params);
% else
%     % Adds TCR kinetic proofreading to the model for Teff
%     %(it only works with 1 MHC at the moment)
%     model = TCR_KPR_module(model,ID,params);
% end

model = TCR_KPR_module(model,ID,params, name);

% Rename Objects with 'species_name'
rename(Pf,sprintf('%s', name));
rename(Pe,sprintf('%s', name));
rename(p,sprintf('epitope_%s', name));
rename(k_up,['k_' name '_up']);
rename(k_xP_deg,['k_x' name '_deg']);
rename(k_P_deg,['k_'  name '_deg']);
rename(k_p_deg,sprintf('k_epitope_%s_deg', name));
rename(k_on,['k_' name '_on']);
