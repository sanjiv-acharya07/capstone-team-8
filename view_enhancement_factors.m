% ========================================================================
%  VIEW ENHANCEMENT FACTORS - ALL DAYS, ALL DRUGS
% ========================================================================
% This script shows how each drug affects the 30 enzyme groups from
% Day 0 through Day 14 for all drugs.
%
% Values close to 1.0 = no change
% Values > 1 = enzyme speeds up (upregulated)
% Values < 1 = enzyme slows down (downregulated)
% Extreme values (>1000 or <0.001) may cause numerical instability
%

clear; clc;

% Reaction names (1-30)
reaction_names = {
    'Citrate synthase (TCA)', ...          % 1
    'Aconitase (TCA)', ...                  % 2
    'Isocitrate dehydrogenase (TCA)', ...  % 3
    'a-ketoglutarate dehydrogenase (TCA)', ... % 4
    'Succinyl-CoA ligase (TCA)', ...       % 5
    'Fumarase (TCA)', ...                  % 6
    'Malate dehydrogenase (TCA)', ...      % 7
    'Complex I (ETC)', ...                 % 8
    'Complex II (ETC)', ...                % 9
    'Complex III (ETC)', ...               % 10
    'Complex IV (ETC)', ...                % 11
    'ATP synthase (OXPHOS)', ...           % 12
    'ADP/ATP translocase (Carrier)', ...   % 13
    'Na+/Ca2+ exchanger (Carrier)', ...    % 14
    'Na+/H+ exchanger (Carrier)', ...      % 15
    'Calcium uniporter (Carrier)', ...     % 16
    'Phosphate carrier (Carrier)', ...     % 17
    'Transhydrogenase (Redox)', ...        % 18
    'Proton leak/UCP (Membrane)', ...      % 19
    'MnSOD (ROS scavenger)', ...           % 20
    'Glutathione peroxidase (ROS)', ...    % 21
    'Thioredoxin reductase cyto (ROS)', ...% 22
    'Glutaredoxin (ROS)', ...              % 23
    'Peroxiredoxin 3 mito (ROS)', ...      % 24
    'Cu,Zn-SOD (ROS)', ...                 % 25
    'Thioredoxin reductase mito (ROS)', ...% 26
    'Peroxiredoxin cyto (ROS)', ...        % 27
    'Glutathione reductase (ROS)', ...     % 28
    'Catalase (ROS)', ...                  % 29
    'Aspartate aminotransferase (AA)'      % 30
};

drugs = {'DOX', 'EPI', 'DAU', 'IDA'};

% Store all extreme values found
all_extremes = {};

for d = 1:length(drugs)
    drug = drugs{d};
    load([drug '.mat'], 'Gene', 'coeff');
    
    fprintf('\n');
    fprintf('================================================================\n');
    fprintf('  %s - Enhancement Factors (Day 0 through Day 14)\n', drug);
    fprintf('================================================================\n');
    
    for day = 0:14
        t = day * 24;  % Convert to hours
        [dmso, the, tox] = uniProtMagSig(Gene, coeff, t);
        
        fprintf('\n--- Day %d ---\n', day);
        fprintf('%-40s %12s %12s %12s\n', 'Reaction', 'DMSO', 'Therapeutic', 'Toxic');
        fprintf('%-40s %12s %12s %12s\n', repmat('-',1,40), repmat('-',1,12), repmat('-',1,12), repmat('-',1,12));
        
        for i = 1:30
            % Check for extreme values
            flag = '';
            
            % Check toxic
            if tox(i) > 1000
                flag = ' <-- EXTREME HIGH';
                all_extremes{end+1} = struct('drug', drug, 'day', day, 'reaction', reaction_names{i}, ...
                    'condition', 'Toxic', 'value', tox(i), 'type', 'high');
            elseif tox(i) < 0.001 && tox(i) > 0
                flag = ' <-- EXTREME LOW';
                all_extremes{end+1} = struct('drug', drug, 'day', day, 'reaction', reaction_names{i}, ...
                    'condition', 'Toxic', 'value', tox(i), 'type', 'low');
            end
            
            % Check therapeutic
            if the(i) > 1000
                flag = ' <-- EXTREME HIGH';
                all_extremes{end+1} = struct('drug', drug, 'day', day, 'reaction', reaction_names{i}, ...
                    'condition', 'Therapeutic', 'value', the(i), 'type', 'high');
            elseif the(i) < 0.001 && the(i) > 0
                flag = ' <-- EXTREME LOW';
                all_extremes{end+1} = struct('drug', drug, 'day', day, 'reaction', reaction_names{i}, ...
                    'condition', 'Therapeutic', 'value', the(i), 'type', 'low');
            end
            
            fprintf('%-40s %12.2e %12.2e %12.2e%s\n', reaction_names{i}, dmso(i), the(i), tox(i), flag);
        end
    end
end

% ========================================================================
%  SUMMARY - Generated from data
% ========================================================================
fprintf('\n');
fprintf('================================================================\n');
fprintf('  SUMMARY OF EXTREME VALUES\n');
fprintf('================================================================\n');

if isempty(all_extremes)
    fprintf('No extreme values found in any drug.\n');
else
    % Group by drug
    for d = 1:length(drugs)
        drug = drugs{d};
        
        % Find first extreme for this drug
        first_extreme = [];
        for e = 1:length(all_extremes)
            if strcmp(all_extremes{e}.drug, drug)
                if isempty(first_extreme) || all_extremes{e}.day < first_extreme.day
                    first_extreme = all_extremes{e};
                end
            end
        end
        
        if isempty(first_extreme)
            fprintf('\n%s: No extreme values found - simulation can complete all 14 days\n', drug);
        else
            fprintf('\n%s: First extreme value at Day %d\n', drug, first_extreme.day);
            fprintf('   Reaction:  %s\n', first_extreme.reaction);
            fprintf('   Condition: %s\n', first_extreme.condition);
            fprintf('   Value:     %.2e\n', first_extreme.value);
            
            % Count total extremes for this drug
            count = 0;
            for e = 1:length(all_extremes)
                if strcmp(all_extremes{e}.drug, drug)
                    count = count + 1;
                end
            end
            fprintf('   Total extreme values across all days: %d\n', count);
        end
    end
end

% ========================================================================
%  CONCLUSIONS - Generated from data
% ========================================================================
fprintf('\n');
fprintf('================================================================\n');
fprintf('  CONCLUSIONS\n');
fprintf('================================================================\n');
fprintf('\n');

for d = 1:length(drugs)
    drug = drugs{d};
    
    % Find if this drug has extremes
    has_extreme = false;
    first_day = 999;
    first_reaction = '';
    first_condition = '';
    first_value = 0;
    
    for e = 1:length(all_extremes)
        if strcmp(all_extremes{e}.drug, drug)
            has_extreme = true;
            if all_extremes{e}.day < first_day
                first_day = all_extremes{e}.day;
                first_reaction = all_extremes{e}.reaction;
                first_condition = all_extremes{e}.condition;
                first_value = all_extremes{e}.value;
            end
        end
    end
    
    if has_extreme
        fprintf('%s: FAILS at Day %d because %s (%s) reaches %.2e,\n', ...
            drug, first_day, first_reaction, first_condition, first_value);
        fprintf('      which is too extreme for the ODE solver to handle.\n\n');
    else
        fprintf('%s: WORKS - all enhancement factors stay within reasonable range\n', drug);
        fprintf('      (between 0.001 and 1000) through Day 14.\n\n');
    end
end