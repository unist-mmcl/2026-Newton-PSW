% run_batch.m — Run a batch of simulations across multiple conditions
%
% Usage
%   Each param_set is a struct containing only the fields to override in STN_constants.mat.
%   The optional 'label' field supplies the result filename suffix. If omitted, the script uses the jm_data basename.
%
% Examples
%   struct('jm_data','alpha_T300.txt')
%     → Saves result_alpha_T300.mat
%   struct('jm_data','alpha_T200.txt','z_init_vel_off',550,'label','T200_v550')
%     → Saves result_T200_v550.mat and overrides z_init_vel_off.

clear; clc;
 
%% ── Define parameter sets ────────────────────────────────────────────────
% Add the desired conditions to the param_sets cell array below.
% Omitted fields use the defaults from STN_constants.mat.

% PE1_list and PE2_list contain pulse energies in mJ/pulse.
PE1_list   = [0;0;0.367836768283788;0;0.098561565008115;0.735673536567575;0;0.063110811958519;0.281002286344975;1.103510304851363;0;0.046721395449284;0.197123130016230;0.498142461190558;1.471347073135151;0;0.037159059559637;0.153544007370550;0.367836768283788;0.735673536567575;1.839183841418938;0;0.030868941378312;0.126221623917038;0.295684695024345;0.562004572689950;0.987044065208501;2.207020609702726;0;0.026409491748672;0.107333322467350;0.248453388121805;0.461796018880203;0.772832596127212;1.248603048938351;2.574857377986514;0;0.023080310436522;0.093442790898569;0.214743661825918;0.394246260032459;0.645554264600712;0.996284922381115;1.518068468584436;2.942694146270301;0;0.020498840528537;0.082776372490444;0.189332435875556;0.344936079349023;0.557892592201911;0.843006859034926;1.229731928768401;1.793901065934184;3.310530914554088;0;0.018438049355201;0.074318119119274;0.169428552953612;0.307088014741100;0.492807825040575;0.735673536567576;1.051487728752707;1.471347073135151;2.075004382170258;3.678367682837877];
PE2_list   = [0;0.735673536567575;0.367836768283788;1.471347073135151;1.372785508127036;0.735673536567575;2.207020609702726;2.143909797744207;1.926018323357751;1.103510304851363;2.942694146270301;2.895972750821016;2.745571016254071;2.444551685079744;1.471347073135151;3.678367682837877;3.641208623278239;3.524823675467327;3.310530914554089;2.942694146270301;1.839183841418938;4.414041219405452;4.383172278027141;4.287819595488415;4.118356524381108;3.852036646715502;3.426997154196951;2.207020609702726;5.149714755973028;5.123305264224356;5.042381433505678;4.901261367851223;4.687918737092825;4.376882159845815;3.901111707034676;2.574857377986514;5.885388292540602;5.862307982104081;5.791945501642033;5.670644630714685;5.491142032508143;5.239834027939891;4.889103370159487;4.367319823956167;2.942694146270301;6.621061829108177;6.600562988579640;6.538285456617732;6.431729393232620;6.276125749759153;6.063169236906266;5.778054970073251;5.391329900339775;4.827160763173993;3.310530914554088;7.356735365675753;7.338297316320552;7.282417246556479;7.187306812722142;7.049647350934654;6.863927540635178;6.621061829108178;6.305247636923046;5.885388292540602;5.281730983505495;3.678367682837877];

%% Simulate a range of vx tilt values
% vx_values = [-10, -5, 0, 5, 10];
% param_sets = cell(1, numel(vx_values));
% for k = 1:numel(vx_values)
%     param_sets{k} = struct( ...
%         'vx_caused_tilted', vx_values(k), ...
%         'label', sprintf('20260831_1064nm_PSW_vx_%2.0f',vx_values(k)), ...
%         'PE1_list', PE1_list, ...
%         'PE2_list', PE2_list, ...
%         'lambda', 1064e-9, ...
%         'MAX', 2e7, ...
%         'tau', 7.14e-9 ...
%     );
% end

% Run a simulation for each quantum state.
condition_values = ["00", "20", "21", "22", "40", "41", "42", "43", "44"];

param_sets = cell(1, numel(condition_values));
% Set the parameters that override the simulation defaults for each quantum state.
for k = 1:numel(condition_values)
    cond = condition_values(k);

    param_sets{k} = struct( ...
        'vx_caused_tilted', 10, ...
        'label',   "20260917_tau40ns_condition_selectivity_MAX1000000_" + cond, ...
        'PE1_list', PE1_list, ...
        'PE2_list', PE2_list, ...
        'tau', 40e-9, ...
        't_ini', -150e-9, ...
        'tend', 150e-9, ...
        'MAX', 1e6, ...
        'jm_data', "alpha_JM_" + cond + ".txt" ...
        );
end
% jm_data names the file in data/ that sets the initial rotational state (e.g., alpha_JM_21.txt selects J=2, |M|=1).
%% ── Run the batch ────────────────────────────────────────────────────────
n_sets = numel(param_sets);
fprintf('Starting the batch with %d parameter sets\n\n', n_sets);
batch_tic = tic;

for k = 1:n_sets
    fprintf('========== Parameter set %d / %d ==========\n', k, n_sets);   % Show batch progress by printing the current set number and the total.
    disp(param_sets{k});   % Display the current parameter set
    run_all(param_sets{k});
    fprintf('\n');
end

fprintf('===== Batch complete. ');
toc(batch_tic);
