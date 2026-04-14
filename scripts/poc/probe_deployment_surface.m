function probe_deployment_surface()
%PROBE_DEPLOYMENT_SURFACE  Answer three open design questions for the
%full PDAC deployment refactor:
%
%   1. Can SimFunction inputs include compartment names?
%   2. Can SimFunction observables include compartment names?
%   3. Which model parameters are time-varying (rate rules / repeatedAssignment)?
%      — these must be added to the evolve→treat handoff.
%
% Run with: matlab -batch "startup; probe_deployment_surface"

fprintf('=== PDAC deployment-surface probe ===\n\n');

immune_oncology_model_PDAC;    % creates `model`
fprintf('Model: %d species, %d parameters, %d compartments, %d rules\n\n', ...
    numel(model.Species), numel(model.Parameters), ...
    numel(model.Compartments), numel(model.Rules));

% ----- Question 3: rule inventory (cheap, do first) -----
fprintf('--- Rule inventory ---\n');
rule_types = arrayfun(@(r) r.RuleType, model.Rules, 'UniformOutput', false);
[u_types, ~, ic] = unique(rule_types);
for i = 1:numel(u_types)
    fprintf('  %-25s : %d\n', u_types{i}, sum(ic == i));
end

% Time-varying params = those appearing as LHS of rate / repeatedAssignment rules.
tv_params = strings(0);
for i = 1:numel(model.Rules)
    r = model.Rules(i);
    if strcmp(r.RuleType, 'rate') || strcmp(r.RuleType, 'repeatedAssignment')
        % r.Rule is "lhs = rhs"; grab lhs
        eq_pos = strfind(r.Rule, '=');
        if ~isempty(eq_pos)
            lhs = strtrim(r.Rule(1:eq_pos(1)-1));
            % Is it a parameter? (vs species/compartment)
            if ~isempty(sbioselect(model, 'Type', 'parameter', 'Name', lhs))
                tv_params(end+1) = string(lhs); %#ok<AGROW>
            end
        end
    end
end
tv_params = unique(tv_params);
fprintf('\nTime-varying parameters (appear in rate/repeatedAssignment rules): %d\n', ...
    numel(tv_params));
for i = 1:min(numel(tv_params), 20)
    fprintf('  %s\n', tv_params(i));
end
if numel(tv_params) > 20
    fprintf('  ... (%d more)\n', numel(tv_params) - 20);
end

% Ditto for compartments.
tv_compartments = strings(0);
for i = 1:numel(model.Rules)
    r = model.Rules(i);
    if strcmp(r.RuleType, 'rate') || strcmp(r.RuleType, 'repeatedAssignment')
        eq_pos = strfind(r.Rule, '=');
        if ~isempty(eq_pos)
            lhs = strtrim(r.Rule(1:eq_pos(1)-1));
            if ~isempty(sbioselect(model, 'Type', 'compartment', 'Name', lhs))
                tv_compartments(end+1) = string(lhs); %#ok<AGROW>
            end
        end
    end
end
tv_compartments = unique(tv_compartments);
fprintf('\nTime-varying compartments: %d\n', numel(tv_compartments));
for i = 1:numel(tv_compartments)
    fprintf('  %s\n', tv_compartments(i));
end

% ----- Question 1: compartment as SimFunction INPUT -----
fprintf('\n--- Q1: compartment in SimFunction inputs ---\n');
try
    comp_name = model.Compartments(1).Name;
    sf_q1 = createSimFunction(model, {comp_name}, {'C1'}, []);
    fprintf('  PASS — createSimFunction accepted compartment "%s" as input\n', comp_name);
    fprintf('  (probing one call too, to confirm runtime override works)\n');
    try
        out = sf_q1(10.0, 30); %#ok<NASGU>
        fprintf('  PASS — override call succeeded\n');
    catch ME_call
        fprintf('  FAIL-at-call — %s\n', ME_call.message);
    end
catch ME
    fprintf('  FAIL — %s\n', ME.message);
end

% ----- Question 2: compartment as SimFunction OBSERVABLE -----
fprintf('\n--- Q2: compartment in SimFunction observables ---\n');
try
    comp_name = model.Compartments(1).Name;
    sf_q2 = createSimFunction(model, {'k_Treg_pro'}, {'C1', comp_name}, []);
    fprintf('  PASS — createSimFunction accepted compartment "%s" as observable\n', comp_name);
catch ME
    fprintf('  FAIL — %s\n', ME.message);
end

fprintf('\n=== probe complete ===\n');
end
