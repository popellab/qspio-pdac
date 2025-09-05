

%% Find P1 species
P1_species = sbioselect(model, 'Name', 'P1', 'Type', 'species');
fprintf('=== P1 Species Found ===\n');
for i = 1:length(P1_species)
    compartment = P1_species(i).Parent.Name;
    initial_amount = get(P1_species(i), 'InitialAmount');
    units = get(P1_species(i), 'InitialAmountUnits');
    fprintf('P1 in %s: Initial = %.2e %s\n', compartment, initial_amount, units);
end
fprintf('\n');

%% Find all reactions involving P1
fprintf('=== Reactions Involving P1 ===\n');
reactions = sbioselect(model, 'Type', 'reaction');
p1_reactions = [];
reaction_count = 0;

for i = 1:length(reactions)
    reaction_str = get(reactions(i), 'Reaction');
    reaction_name = get(reactions(i), 'Name');
    reaction_rate = get(reactions(i), 'ReactionRate');
    
    % Check if reaction involves P1 (case insensitive)
    if contains(upper(reaction_str), 'P1') || contains(upper(reaction_rate), 'P1')
        reaction_count = reaction_count + 1;
        p1_reactions = [p1_reactions reactions(i)];
        
        fprintf('\n--- Reaction %d: %s ---\n', reaction_count, reaction_name);
        fprintf('Reaction: %s\n', reaction_str);
        fprintf('Rate: %s\n', reaction_rate);
        
        % Check for notes
        try
            notes = get(reactions(i), 'Notes');
            if ~isempty(notes)
                fprintf('Notes: %s\n', notes);
            end
        catch
            % No notes available
        end
    end
end

if reaction_count == 0
    fprintf('❌ No reactions found involving P1\n');
else
    fprintf('\n✅ Found %d reactions involving P1\n', reaction_count);
end

%% Find all rules involving P1
fprintf('\n=== Rules Involving P1 ===\n');
rules = sbioselect(model, 'Type', 'rule');
p1_rules = [];
rule_count = 0;

for i = 1:length(rules)
    rule_str = get(rules(i), 'Rule');
    rule_type = get(rules(i), 'RuleType');
    
    % Check if rule involves P1 (case insensitive)
    if contains(upper(rule_str), 'P1')
        rule_count = rule_count + 1;
        p1_rules = [p1_rules rules(i)];
        
        fprintf('\n--- Rule %d ---\n', rule_count);
        fprintf('Type: %s\n', rule_type);
        fprintf('Rule: %s\n', rule_str);
        
        % Check for notes
        try
            notes = get(rules(i), 'Notes');
            if ~isempty(notes)
                fprintf('Notes: %s\n', notes);
            end
        catch
            % No notes available
        end
    end
end

if rule_count == 0
    fprintf('❌ No rules found involving P1\n');
else
    fprintf('\n✅ Found %d rules involving P1\n', rule_count);
end

%% Check parameters involving P1
fprintf('\n=== Parameters Involving P1 ===\n');
parameters = sbioselect(model, 'Type', 'parameter');
p1_param_count = 0;

for i = 1:length(parameters)
    param_name = get(parameters(i), 'Name');
    
    % Check if parameter name involves P1
    if contains(upper(param_name), 'P1')
        p1_param_count = p1_param_count + 1;
        param_value = get(parameters(i), 'Value');
        param_units = get(parameters(i), 'ValueUnits');
        
        fprintf('Parameter: %s = %.2e %s\n', param_name, param_value, param_units);
        
        % Check for notes
        try
            notes = get(parameters(i), 'Notes');
            if ~isempty(notes)
                fprintf('  Notes: %s\n', notes);
            end
        catch
            % No notes available
        end
    end
end

if p1_param_count == 0
    fprintf('❌ No parameters found involving P1\n');
else
    fprintf('\n✅ Found %d parameters involving P1\n', p1_param_count);
end

%% Summary
fprintf('\n=== SUMMARY ===\n');
fprintf('P1 species found: %d\n', length(P1_species));
fprintf('Reactions involving P1: %d\n', reaction_count);
fprintf('Rules involving P1: %d\n', rule_count);
fprintf('Parameters involving P1: %d\n', p1_param_count);

%% Check specifically for GVAX antigen release reaction
fprintf('\n=== GVAX Antigen Release Check ===\n');
gvax_antigen_rxn = sbioselect(model, 'Type', 'reaction', 'Name', 'GVAX_antigen_release');
if ~isempty(gvax_antigen_rxn)
    fprintf('✅ GVAX_antigen_release reaction found:\n');
    fprintf('   Reaction: %s\n', get(gvax_antigen_rxn, 'Reaction'));
    fprintf('   Rate: %s\n', get(gvax_antigen_rxn, 'ReactionRate'));
else
    fprintf('❌ GVAX_antigen_release reaction NOT found\n');
end

fprintf('\n=== Inspection Complete ===\n');
