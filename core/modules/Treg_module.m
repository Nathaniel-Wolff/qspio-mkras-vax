% Treg Module
%
% Models Treg transport and activation by APCs [Use before antigen corresponding module]
%
% Inputs: model        -- SimBiology model object with four compartments
%         params       -- object containing model parameter Values, Units, and Notes:
%         antigen_names-- array of the names of antigens
%
% Outputs: model -- SimBiology model object with new Tcell module


function model = Treg_module(model,params, antigen_names)

% Species Names
species_name = 'Treg';
%antigen = 'P0';

% Add Species (final names — no rename pattern)
% Naive T cells
nCD4_C  = addspecies(model.Compartment(1),'nCD4',params.nCD4_C.Value/params.nCD4_div.Value,'InitialAmountUnits','cell');
    set(nCD4_C,'Notes',['Number of naive ' species_name ' cells in the central compartment']);
nCD4_P  = addspecies(model.Compartment(2),'nCD4',params.nCD4_P.Value/params.nCD4_div.Value,'InitialAmountUnits','cell');
    set(nCD4_P,'Notes',['Number of naive ' species_name ' cells in the peripheral compartment']);
nCD4_LN = addspecies(model.Compartment(4),'nCD4',params.nCD4_LN.Value/params.nCD4_div.Value,'InitialAmountUnits','cell', 'Notes', ['Number of naive ' species_name ' cells in the lymph node']);
% Activated T cells

%For mKRAS, is now able to distinguish ATregs and MTregs and primed by different mkras variants
for k = 1:numel(antigen_names)
    aTreg = addspecies(model.Compartment(4),['aTreg_', antigen_names{k}],0,'InitialAmountUnits','cell', 'Notes', ['Number of activated ' species_name ' cells in the lymph node, primed by ' antigen_names{k}]);
    % Mature T cells
    Treg_C = addspecies(model.Compartment(1),['Treg_', antigen_names{k}],0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the central compartment, primed by ', antigen_names{k}]);
    Treg_P = addspecies(model.Compartment(2),['Treg_', antigen_names{k}],0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the peripheral compartment, primed by ', antigen_names{k}]);
    Treg_T = addspecies(model.Compartment(3),['Treg_', antigen_names{k}],0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the tumor compartment, primed by ', antigen_names{k}]);
    Treg_LN = addspecies(model.Compartment(4),['Treg_', antigen_names{k}],0,'InitialAmountUnits','cell', 'Notes', ['Number of ' species_name ' cells in the lymph node compartment, primed by ', antigen_names{k}]);
end


% Add Hill Functions for APC/mAPC
H_APC = 'H_APC_Treg';
% Corrected 12-25-26: Forming total Tregs over all antigens here
%Referred to by same name in Teff module
% Add Treg Variable
Treg_sum_expr = strjoin(cellfun(@(a) ['V_T.Treg_', a], antigen_names, 'UniformOutput', false), ' + ');
addrule(model, ['Tregs_ = ', Treg_sum_expr], 'repeatedAssignment');

% Add Parameters (final names — no rename pattern)
div_Treg = addparameter(model,'div_Treg',params.nCD4_div.Value,'ValueUnits',params.nCD4_div.Units, 'Notes', 'T Cell Diversity ');
div_Treg.UserData.Source = params.nCD4_div.Notes;
    div_Treg.UserData.derivedFrom = params.nCD4_div.derivedFrom;
n_CD4_clones = addparameter(model,'n_CD4_clones',params.n_clones_slf.Value,'ValueUnits',params.n_clones_slf.Units, 'Notes', 'Number of self-antigen-specific T cell clones ');
n_CD4_clones.UserData.Source = params.n_clones_slf.Notes;
    n_CD4_clones.UserData.derivedFrom = params.n_clones_slf.derivedFrom;
p = addparameter(model,'q_nCD4_LN_in',params.q_nCD4_LN_in.Value,'ValueUnits',params.q_nCD4_LN_in.Units, 'Notes', 'Rate of naive T cell transport into the LN ');
p.UserData.Source = params.q_nCD4_LN_in.Notes;
    p.UserData.derivedFrom = params.q_nCD4_LN_in.derivedFrom;
p = addparameter(model,'q_Treg_LN_out',params.q_CD4_LN_out.Value,'ValueUnits',params.q_CD4_LN_out.Units, 'Notes', 'Rate of activated T cell transport out of the LN ');
p.UserData.Source = params.q_CD4_LN_out.Notes;
    p.UserData.derivedFrom = params.q_CD4_LN_out.derivedFrom;
p = addparameter(model,'q_nCD4_LN_out',params.q_nCD4_LN_out.Value,'ValueUnits',params.q_nCD4_LN_out.Units, 'Notes', 'Rate of naive T cell transport out of the LN ');
p.UserData.Source = params.q_nCD4_LN_out.Notes;
    p.UserData.derivedFrom = params.q_nCD4_LN_out.derivedFrom;
p = addparameter(model,'k_Treg_act',params.k_nCD4_act.Value,'ValueUnits',params.k_nCD4_act.Units, 'Notes', 'Treg activation rate');
p.UserData.Source = params.k_nCD4_act.Notes;
    p.UserData.derivedFrom = params.k_nCD4_act.derivedFrom;
p = addparameter(model,'k_Treg_pro',params.k_Treg_pro.Value,'ValueUnits',params.k_Treg_pro.Units, 'Notes', 'Treg proliferation rate');
p.UserData.Source = params.k_Treg_pro.Notes;
    p.UserData.derivedFrom = params.k_Treg_pro.derivedFrom;
p = addparameter(model,'k_Treg_death',params.k_Treg_death.Value,'ValueUnits',params.k_Treg_death.Units, 'Notes', 'Treg death rate');
p.UserData.Source = params.k_Treg_death.Notes;
    p.UserData.derivedFrom = params.k_Treg_death.derivedFrom;
p = addparameter(model,'k_Treg_pro_tumor',params.k_Treg_pro_tumor.Value,...
    'ValueUnits',params.k_Treg_pro_tumor.Units,...
    'Notes', 'Tumor-local Treg proliferation rate (Ki67+ 30-60% in PDAC TME)');
p.UserData.Source = params.k_Treg_pro_tumor.Notes;
    p.UserData.derivedFrom = params.k_Treg_pro_tumor.derivedFrom;
p = addparameter(model,'rho_Treg_max',params.rho_Treg_max.Value,...
    'ValueUnits',params.rho_Treg_max.Units,...
    'Notes', 'Max Treg density in tumor (carrying capacity for local proliferation)');
p.UserData.Source = params.rho_Treg_max.Notes;
    p.UserData.derivedFrom = params.rho_Treg_max.derivedFrom;

% apCAF→Treg-cap pathway retired 2026-05-01: counterfactual SBI (apCAF rate
% pinned at ~0) showed the data prefers the apCAF-driven additional Treg
% carrying capacity off — D²_post/D²_prior improved 0.91 → 0.85, treg_density
% reachability rose, cd4_helper dropped out of LIKELY_MISSPECIFIED. The
% antigen-specific induced-Treg contribution via k_apCAF_iTreg (appended to
% the existing Th→Treg flux in fibroblast_module_enhanced) remains as the
% biologically supported apCAF→Treg coupling.
% CD8_50_Tcap (formerly registered here for the Th inflammation Hill) was
% RETIRED 2026-06-22 with that Hill — see Th_module route-2 fix.
p = addparameter(model,'q_Treg_P_in',params.q_CD4_P_in.Value,'ValueUnits',params.q_CD4_P_in.Units, 'Notes', 'rate of Treg transport into the peripheral compartment ');
p.UserData.Source = params.q_CD4_P_in.Notes;
    p.UserData.derivedFrom = params.q_CD4_P_in.derivedFrom;
p = addparameter(model,'q_Treg_P_out',params.q_CD4_P_out.Value,'ValueUnits',params.q_CD4_P_out.Units, 'Notes', 'rate of Treg transport out of the peripheral compartment ');
p.UserData.Source = params.q_CD4_P_out.Notes;
    p.UserData.derivedFrom = params.q_CD4_P_out.derivedFrom;
p = addparameter(model,'q_Treg_T_in',params.q_CD4_T_in.Value,'ValueUnits',params.q_CD4_T_in.Units, 'Notes', 'rate of Treg transport into the tumor compartment ');
p.UserData.Source = params.q_CD4_T_in.Notes;
    p.UserData.derivedFrom = params.q_CD4_T_in.derivedFrom;
p = addparameter(model,'q_nCD4_P_in',params.q_nCD4_P_in.Value,'ValueUnits',params.q_nCD4_P_in.Units, 'Notes', 'rate of naive Treg transport into the peripheral compartment ');
p.UserData.Source = params.q_nCD4_P_in.Notes;
    p.UserData.derivedFrom = params.q_nCD4_P_in.derivedFrom;
p = addparameter(model,'q_nCD4_P_out',params.q_nCD4_P_out.Value,'ValueUnits',params.q_nCD4_P_out.Units, 'Notes', 'rate of naive Treg transport out of the peripheral compartment');
p.UserData.Source = params.q_nCD4_P_out.Notes;
    p.UserData.derivedFrom = params.q_nCD4_P_out.derivedFrom;
p = addparameter(model,'Q_nCD4_thym',params.Q_nCD4_thym.Value,'ValueUnits',params.Q_nCD4_thym.Units, 'Notes', 'Thymic output of naive Treg cells');
p.UserData.Source = params.Q_nCD4_thym.Notes;
    p.UserData.derivedFrom = params.Q_nCD4_thym.derivedFrom;
p = addparameter(model,'k_nCD4_pro',params.k_nCD4_pro.Value,'ValueUnits',params.k_nCD4_pro.Units, 'Notes', 'rate of naive Treg proliferation ');
p.UserData.Source = params.k_nCD4_pro.Notes;
    p.UserData.derivedFrom = params.k_nCD4_pro.derivedFrom;
K_nTreg_pro = addparameter(model,'K_nTreg_pro',params.K_nT_pro.Value,'ValueUnits',params.K_nT_pro.Units, 'Notes', 'half-maximal peripheral proliferation of naive Treg');
K_nTreg_pro.UserData.Source = params.K_nT_pro.Notes;
    K_nTreg_pro.UserData.derivedFrom = params.K_nT_pro.derivedFrom;
p = addparameter(model,'k_nTreg_death',params.k_nT_death.Value,'ValueUnits',params.k_nT_death.Units, 'Notes', 'rate of naive Treg death ');
p.UserData.Source = params.k_nT_death.Notes;
    p.UserData.derivedFrom = params.k_nT_death.derivedFrom;

p = addparameter(model,'f_nTreg',params.f_nTreg.Value,'ValueUnits',params.f_nTreg.Units, 'Notes', 'Fraction of naturally-occurring Tregs');
p.UserData.Source = params.f_nTreg.Notes;
    p.UserData.derivedFrom = params.f_nTreg.derivedFrom;

k_Treg_CD8_exh = addparameter(model,'k_Treg_CD8_exh',params.k_Treg_CD8_exh.Value,'ValueUnits',params.k_Treg_CD8_exh.Units, 'Notes', params.k_Treg_CD8_exh.Notes);
k_Treg_CD8_exh.UserData.Source = params.k_Treg_CD8_exh.Notes;
    k_Treg_CD8_exh.UserData.derivedFrom = params.k_Treg_CD8_exh.derivedFrom;

% Antigen Default Hill Function
%Can be made more clean later, but here is set to same value for all ags
%Needs to be researched to determine maximal effect for each ag
%Could be supplied as user known info 

%Next - need to fix this so it points at pMHC-II complex count on mature APCs in the LN
%See where it is in the model
%also need to update the APC module to handle different peptide
%concentrations as processing occurs
%also needs to account for different per peptide–MHC-II binding (use
%NetMHCIIpan)
for k = numel(antigen_names)
    p = addparameter(model,['H_' antigen_names{k}], 1,'ValueUnits','dimensionless','ConstantValue',false, 'Notes', ['Hill function of tumor antigen ' antigen_names{k}]);
end 

% Add Reactions
% Thymic output of naive T cell
reaction = addreaction(model,'null -> V_C.nCD4');
    set(reaction,'ReactionRate','Q_nCD4_thym/div_Treg');
    set(reaction,'Notes','Thymic output of naive T cell to blood');
% Naive T cell proliferation in the peripheral compartment and the LN compartment
reaction = addreaction(model,'null -> V_P.nCD4');
    set(reaction,'ReactionRate','k_nCD4_pro/div_Treg*V_P.nCD4/(K_nTreg_pro/div_Treg+V_P.nCD4)');
    set(reaction,'Notes','Naive T cell proliferation in the peripheral compartment');
reaction = addreaction(model,'null -> V_LN.nCD4');
    set(reaction,'ReactionRate','k_nCD4_pro/div_Treg*V_LN.nCD4/(K_nTreg_pro/div_Treg+V_LN.nCD4)');
    set(reaction,'Notes','Naive T cell proliferation in the TDLN compartment');
% Naive T cell death
reaction = addreaction(model,'V_P.nCD4 -> null');
    set(reaction,'ReactionRate','k_nTreg_death*V_P.nCD4');
    set(reaction,'Notes','Naive T cell death in the peripheral compartment');
reaction = addreaction(model,'V_C.nCD4 -> null');
    set(reaction,'ReactionRate','k_nTreg_death*V_C.nCD4');
    set(reaction,'Notes','Naive T cell death in the central compartment');
reaction = addreaction(model,'V_LN.nCD4 -> null');
    set(reaction,'ReactionRate','k_nTreg_death*V_LN.nCD4');
    set(reaction,'Notes','Naive T cell death in the TDLN compartment');
% Naive T cell transport into and out of the peripheral compartment
reaction = addreaction(model,'V_C.nCD4 -> V_P.nCD4');
    set(reaction,'ReactionRate','q_nCD4_P_in*V_C.nCD4');
    set(reaction,'Notes','Naive T cell entry into the peripheral compartment');
reaction = addreaction(model,'V_P.nCD4 -> V_C.nCD4');
    set(reaction,'ReactionRate','q_nCD4_P_out*V_P.nCD4');
    set(reaction,'Notes','Naive T cell exit from the peripheral compartment');
% Naive T cell transport into and out of the lymph node
reaction = addreaction(model,'V_C.nCD4 -> V_LN.nCD4');
    set(reaction,'ReactionRate','q_nCD4_LN_in*V_C.nCD4');
    set(reaction,'Notes','Naive T cell entry into the lymph node');
reaction = addreaction(model,'V_LN.nCD4 -> V_C.nCD4');
    set(reaction,'ReactionRate','q_nCD4_LN_out*V_LN.nCD4');
    set(reaction,'Notes','Naive T cell exit from the lymph node');

 % Constitutive activation for naturally occurring Tregs
 %Simply bookkeeping losses of nCD4s in the LN due to activation
 %Reminder - This reaction rate IS independent of cDC2-count AND Antigen
 %See H_APC_Treg addrule block comment (in APC_Module) for details. 
 
 reaction = addreaction(model,'V_LN.nCD4 -> null');
 set(reaction,'ReactionRate',['f_nTreg*k_Treg_act*' H_APC '*V_LN.nCD4']);
 set(reaction,'Notes','Constitutive Treg activation (antigen-independent)');

for k = 1:numel(antigen_names)
    % Naive T cell activation (antigen-dependent for induced Tregs)
    %Updated for mKRAS, but rates remain constant for all primed groups
    %this may need to be changed later to account for differences in
    %activation per antigen. Can require different parameters. 
    %See notes in Hill function above. 

    %antigen dependent activation for naturally occurring Tregs 
    %need to change the rate

    %depletion of lymph node naive CD4s
    naive_CD4_depletion_on_priming_rxtn = 'V_LN.nCD4 -> null';
    ag_dependent_naive_Tcell_activation_rxtn_rate = sprintf('(1-f_nTreg)*k_Treg_act* %s *H_ %s *V_LN.nCD4', H_APC, antigen_names{k});
    reaction = addreaction(model, naive_CD4_depletion_on_priming_rxtn, 'Name', [getVarName(naive_CD4_depletion_on_priming_rxtn), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', ag_dependent_naive_Tcell_activation_rxtn_rate);
    set(reaction,'Notes',sprintf('Naive T cell activation (antigen-dependent), for cells primed by %s', antigen_names{k}));
       
    ag_dependent_naive_Tcell_activation_rxtn = sprintf('null -> V_LN.aTreg_%s', antigen_names{k});
    ag_dependent_naive_Tcell_activation_rxtn_rate = sprintf(['(1-f_nTreg)*k_Treg_act* %s *H_ %s *V_LN.nCD4*n_CD4_clones'], H_APC, antigen_names{k}  );
    reaction = addreaction(model, ag_dependent_naive_Tcell_activation_rxtn, 'Name', [getVarName(ag_dependent_naive_Tcell_activation_rxtn), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', ag_dependent_naive_Tcell_activation_rxtn_rate);
    set(reaction,'Notes', sprintf('Naive T cell activation (antigen-dependent), for cells primed by %s', antigen_names{k}));
 
    % Activated T cell proliferation (homeostatic, not clonal expansion)
    
    prolif_rxtn_1 = sprintf('V_LN.aTreg_%s -> null', antigen_names{k});
    prolif_rxtn_1_rate = sprintf('k_Treg_pro*V_LN.aTreg_%s', antigen_names{k});
    reaction = addreaction(model, prolif_rxtn_1, 'Name', [getVarName(prolif_rxtn_1), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate',prolif_rxtn_1_rate);
    set(reaction,'Notes', ...
    sprintf('a%s_%s cell proliferation', species_name, antigen_names{k}));
    
    %Reminder - no prefix on Treg refers to mature Tregs
    prolif_rxtn_2 = sprintf('null -> V_LN.Treg_%s', antigen_names{k});
    prolif_rxtn_2_rate = sprintf('k_Treg_pro*V_LN.aTreg_%s', antigen_names{k});
    reaction = addreaction(model,prolif_rxtn_2);
    set(reaction,'ReactionRate',prolif_rxtn_2_rate, 'Name', [getVarName(prolif_rxtn_2), '_', char(antigen_names{k})]);
    set(reaction,'Notes', sprintf('a%s_%s cell proliferation', species_name, antigen_names{k})); %change this note
end

for k = 1:numel(antigen_names)
    %Mature T cell Death
    death_rxtn_central = sprintf('V_C.Treg_%s -> null', antigen_names{k});
    death_rxtn_1_central_rate = sprintf('k_Treg_death*V_C.Treg_%s', antigen_names{k});
    reaction = addreaction(model, death_rxtn_central, 'Name', [getVarName(death_rxtn_central), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', death_rxtn_1_central_rate);
    set(reaction,'Notes', sprintf('T cell death in the central compartment; cells primed by %s', antigen_names{k}));
    
    death_rxtn_peripheral = sprintf('V_P.Treg_%s -> null', antigen_names{k});
    death_rxtn_peripheral_rate = sprintf('k_Treg_death*V_P.Treg_%s', antigen_names{k});
    reaction = addreaction(model, death_rxtn_peripheral, 'Name', [getVarName(death_rxtn_peripheral), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate',death_rxtn_peripheral_rate);
    set(reaction,'Notes', sprintf('T cell death in the peripheral compartment; cells primed by %s', antigen_names{k}));
    
    death_rxtn_ln = sprintf('V_LN.Treg_%s -> null', antigen_names{k});
    death_rxtn_ln_rate = sprintf('k_Treg_death*V_LN.Treg_%s', antigen_names{k});
    reaction = addreaction(model, death_rxtn_ln, 'Name', [getVarName(death_rxtn_ln), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', death_rxtn_ln_rate);
    set(reaction,'Notes',sprintf('T cell death in the lymph node compartment; cells primed by %s', antigen_names{k}));
    
    
    % Tumor-local homeostatic Treg death. RESTORED 2026-07-13 (see below); it had been
    % removed 2026-06-17 ("Proposal 1"), which structurally guaranteed the sign inversion
    % documented in notes/model/tcell_carrying_capacity_inversion.md.
    %
    % WHY IT HAD TO COME BACK. With no tumoral death, the only loss balancing the (strictly
    % positive) Treg influx -- trafficking q_Treg_T_in, Th->Treg conversion, apCAF-driven
    % conversion -- is the logistic term itself. So the steady state REQUIRES
    %   I + k_Treg_pro_tumor*Treg*(1 - Treg/cap) = 0   with I > 0
    % which forces the logistic factor NEGATIVE, i.e. Treg > cap. ALWAYS, for EVERY value of
    % rho_Treg_max. The pool could not sit below its own carrying capacity, so the renewal
    % reaction ran permanently as a quadratic SINK whose strength scales with
    % k_Treg_pro_tumor. Consequences, all confirmed by qsp_sim sweeps:
    %   - 4x k_Treg_pro_tumor  -> 0.804x tumoral Treg   (MORE proliferation, FEWER Tregs)
    %   - low-dose cyclophosphamide, whose whole purpose here is Treg depletion and which acts
    %     by damping this very reaction (gvax_module appends *(1 - Emax_Cy_Treg*...)), came out
    %     +23% Treg at Emax=0.9 -- damping a sink ADDS cells. The drug ran backwards.
    %   - influx sensitivity was square-rooted (dln Treg/dln influx = 0.27), so the observed
    %     nivo Treg response (2.64x) would have needed a 14.4x influx change.
    %
    % The 2026-06-17 rationale was that Treg* = cap*(1 - k_Treg_death/k_Treg_pro_tumor) is a
    % near-cancellation of two comparable anchored rates (Ki67 k_Treg_pro_tumor=0.131+/-0.073;
    % deuterium k_Treg_death=0.074+/-0.024) and was therefore scale-degenerate. That was a real
    % problem -- but it is a property of the LOGISTIC form, not of the death term. With the
    % saturating renewal below, there is no such knife-edge: the steady state stays finite,
    % positive and monotone straight through k_Treg_pro_tumor == k_Treg_death (verified by
    % sweep), because the influx regularizes it. So we get identifiability AND the right sign.
    %Updated for mKRAS variants
    tumor_local_hm_Treg_death_rxtn = sprintf('V_T.Treg_%s -> null', antigen_names{k});
    tumor_local_hm_Treg_death_rxtn_rate = sprintf('k_Treg_death*V_T.Treg_%s', antigen_names{k});
    reaction = addreaction(model, tumor_local_hm_Treg_death_rxtn, 'Name', [getVarName(tumor_local_hm_Treg_death_rxtn), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', tumor_local_hm_Treg_death_rxtn_rate);
    set(reaction,'Notes',sprintf('Tumor-local homeostatic Treg death (restored 2026-07-13). Bounds the pool so it can sit BELOW its half-saturation density; without it the renewal reaction is forced permanently negative and inverts. Shares the k_Treg_death deuterium anchor with the circulating compartments. For cells primed by %s', antigen_names{k} ));
    
    % T cell clearance upon Ag clearance (only induced Tregs, not nTregs)
    Treg_ag_clear_rxtn = sprintf('V_T.Treg_%s -> null', antigen_names{k});
    Treg_ag_clear_rxtn_rate = sprintf('(1-f_nTreg)*k_cell_clear*V_T.Treg_%s*(K_C2_recruit/(C_total^2 + K_C2_recruit))', antigen_names{k});
    reaction = addreaction(model, Treg_ag_clear_rxtn, 'Name', [getVarName(Treg_ag_clear_rxtn), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', Treg_ag_clear_rxtn_rate);
    set(reaction,'Notes', sprintf('Induced Treg clearance upon antigen clearance (nTregs persist); cells primed by %s', antigen_names{k}));
    
    % Tumor-local Treg proliferation (PDAC TME-driven)
    % Carrying capacity scales with apCAF density (Fix 2): apCAFs are the
    % dedicated Treg-inducing CAF subtype (Elyada 2019, Huang 2022). This
    % decouples Treg cap from the effector CD8 pool so that TGFb blockade
    % → fewer iCAF->apCAF conversions → apCAF ↓ → Treg cap ↓ (correct
    % direction), instead of TGFb blockade → more CD8 → higher Treg cap.
    % V_T.apCAF is a forward reference to fibroblast_module_enhanced;
    % SimBiology resolves it at simulation time.
    
    %12-26-2026: Corrected denominator ceiling to refer to total TRegs
    tme_driven_Treg_prolif_rxtn = sprintf('null -> V_T.Treg_%s', antigen_names{k});
    tme_driven_Treg_prolif_rxtn_rate = sprintf('k_Treg_pro_tumor*V_T.Treg_%s/(1 + Tregs_/(rho_Treg_max*V_T + cell))', antigen_names{k}, antigen_names{k});
    reaction = addreaction(model, tme_driven_Treg_prolif_rxtn, 'Name', [getVarName(tme_driven_Treg_prolif_rxtn), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', tme_driven_Treg_prolif_rxtn_rate);
    set(reaction,'Notes',sprintf('Tumor-local Treg renewal, SATURATING in density (rho_Treg_max*V_T is the half-saturation density, NOT a hard ceiling). Reformulated 2026-07-13 from the unclamped logistic, which -- with the tumoral death removed on 2026-06-17 -- was forced permanently negative and ran as a quadratic sink (see the death reaction above and notes/model/tcell_carrying_capacity_inversion.md). This form is monotone in k_Treg_pro_tumor and in influx at every density, so the Cy throttle that gvax_module appends here (*(1 - Emax_Cy_Treg*...)) now correctly REMOVES Tregs instead of adding them. The pool is bounded by k_Treg_death (restored above), not by the cap. k_Treg_pro_tumor keeps its Ki67 submodel anchor. Mechanism-specific losses remain explicit: Cy depletion (gvax_module) and post-eradication clearance (below). The apCAF-driven additive cap (rho_Treg_apCAF_extra*H_apCAF) was retired 2026-05-01; an antigen-specific induced-Treg contribution (k_apCAF_iTreg, fibroblast_module_enhanced) remains the residual apCAF→Treg coupling. For cells primed with %s', antigen_names{k}));
    
    % T cell transport
    %Updated for mKRAS variants
    % Central & Peripheral
    Treg_central_to_peripheral_rxtn = sprintf('V_C.Treg_%s -> V_P.Treg_%s', antigen_names{k}, antigen_names{k});
    Treg_central_to_peripheral_rxtn_rate = sprintf('q_Treg_P_in*V_C.Treg_%s', antigen_names{k});
    reaction = addreaction(model, Treg_central_to_peripheral_rxtn, 'Name', [getVarName(Treg_central_to_peripheral_rxtn), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', Treg_central_to_peripheral_rxtn_rate);
    set(reaction,'Notes',sprintf('T cell transport into the peripheral compartment; cells primed by %s', antigen_names{k}));
    
    Treg_peripheral_to_central_rxtn = sprintf('V_P.Treg_%s -> V_C.Treg_%s', antigen_names{k}, antigen_names{k});
    Treg_peripheral_to_central_rxtn_rate = sprintf('q_Treg_P_out*V_P.Treg_%s', antigen_names{k});
    reaction = addreaction(model, Treg_peripheral_to_central_rxtn, 'Name', [getVarName(Treg_peripheral_to_central_rxtn), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', Treg_peripheral_to_central_rxtn_rate);
    set(reaction,'Notes',sprintf('T cell transport out of the peripheral compartment; cells primed by %s', antigen_names{k}));

    % Central & tumor
    Treg_central_to_tumor_rxtn = sprintf('V_C.Treg_%s -> V_T.Treg_%s', antigen_names{k}, antigen_names{k});
    Treg_central_to_tumor_rxtn_rate = sprintf('q_Treg_T_in*V_T*V_C.Treg_%s*(C_total^2/(C_total^2 + K_C2_recruit))*H_vasc', antigen_names{k});
    reaction = addreaction(model, Treg_central_to_tumor_rxtn, 'Name', [getVarName(Treg_central_to_tumor_rxtn), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', Treg_central_to_tumor_rxtn_rate);
    set(reaction,'Notes',sprintf('T cell transport into the tumor compartment; cells primed by %s', antigen_names{k}));
    
    % Central & LN
    Treg_ln_to_central_rxtn = sprintf('V_LN.Treg_%s -> V_C.Treg_%s', antigen_names{k}, antigen_names{k});
    Treg_ln_to_central_rxtn_rate = sprintf('q_Treg_LN_out*V_LN.Treg_%s', antigen_names{k});
    reaction = addreaction(model, Treg_ln_to_central_rxtn, 'Name', [getVarName(Treg_ln_to_central_rxtn_rate), '_', char(antigen_names{k})]);
    set(reaction,'ReactionRate', Treg_ln_to_central_rxtn_rate);
    set(reaction,'Notes',sprintf('T cell transport out of the lymph node compartment; cells primed by %s', antigen_names{k}));
end

% Get Model Rules for Updating
model_rules = get(model,'Rules');

% Update Total T Cells in tumor (Rule 3)
Tcell_rule = model_rules(3);
rule = get(Tcell_rule,'Rule');
set(Tcell_rule,'Rule',[rule '+V_T.' species_name]);

% Update Total T Cells in LN (Rule 4)
Tcell_rule = model_rules(4);
rule = get(Tcell_rule,'Rule');
set(Tcell_rule,'Rule',[rule '+V_LN.' species_name]);

warning('off','SimBiology:DimAnalysisNotDone_MatlabFcn_Dimensionless');
end

%function for naming rxtns from their var names
function name = getVarName(x)
    name = char(inputname(1));
end
