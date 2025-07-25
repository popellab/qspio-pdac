close all
clear all
% Load the data
load('QSPIO-HCC/simulation_results/cabo_nivo/simulation_result.mat');
PSA_plot_Waterfall(simDataPSApost,model,params_in,params_out)
%%
plaus_index = params_out.iPatientPlaus;
% Get the number of patients and data size
num_patients = length(plaus_index);
num_features = size(simDataPSApost(plaus_index(1)).simData.Data, 2);
feature_names = simDataPSApost(plaus_index(1)).simData.DataNames;  % 24x1 cell array of feature names

% Define combinations of features to try
feature_combinations = {
    {'CD8FoxP3ratio_T', 'MDSC_density', 'CAF_density', 'TGFb'}
    };

%{
feature_combinations = {
    {'CD8FoxP3ratio_T', 'MDSC_density', 'CAF_density'},
    {'CD8FoxP3ratio_T', 'CAF_density', 'TGFb'},   
    {'CD8FoxP3ratio_T', 'TGFb', 'MDSC_density'}
    % Add more combinations as needed
};


feature_combinations = {
    {'CD8FoxP3ratio_T', 'MDSC_density'},
    {'CD8FoxP3ratio_T', 'CAF_density', },   
    {'CD8FoxP3ratio_T', 'TGFb', }
    % Add more combinations as needed
};

feature_combinations = {
    {'CD8FoxP3ratio_T'},
    {'Teff_density'},   
    {'CAF_density'},
    {'MDSC_density'},
    % Add more combinations as needed
};
%}
% Initialize the figure for plotting
figure;
hold on;

% Colors for different ROC curves (optional)
colors = lines(length(feature_combinations));

% Iterate over each combination of selected features
for comb_idx = 1:length(feature_combinations)
    
    selected_feature_names = feature_combinations{comb_idx};  % Get current feature combination
    
    % Find the indices of the selected feature names
    [~, selected_feature_indices] = ismember(selected_feature_names, feature_names);
    
    % Check for missing features (i.e., ones not found in feature_names)
    missing_features = selected_feature_indices == 0;
    if any(missing_features)
        fprintf('Warning: The following features were not found:\n');
        disp(selected_feature_names(missing_features));
        % Remove missing indices to proceed without them
        selected_feature_indices(missing_features) = [];
        selected_feature_names(missing_features) = [];
    end
    
    % Initialize a cell array to hold the combined data (labels + selected features)
    combined_data = cell(num_patients, length(selected_feature_indices) + 1);  % Adjust for selected features
    
    % Fill the cell array with labels and selected data
    for i = 1:num_patients
        % Map 'SD' and 'PD' to 'NR', and 'CR/PR' to 'R'
        if any(strcmp(params_out.RECIST(plaus_index(i)), {'SD', 'PD'}))
            combined_data{i, 1} = 'NR';  % Non-Responder
        else
            combined_data{i, 1} = 'R';  % Responder
        end
        combined_data(i, 2:end) = num2cell(simDataPSApost(plaus_index(i)).simData.Data(1, selected_feature_indices));
    end
    
    % Step 1: Extract labels and inputs from combined data
    labels = combined_data(:, 1);  % Extract labels (first column)
    inputs = cell2mat(combined_data(:, 2:end));  % Extract inputs (convert cell array to numeric matrix)
    
    % Ensure that labels are character arrays or strings
    labels = cellfun(@char, labels, 'UniformOutput', false);  % Convert all elements in 'labels' to character arrays
    
    % Step 2: Split the data into training (70%) and testing (30%)
    cv = cvpartition(size(inputs, 1), 'HoldOut', 0.3);  % Create partition
    trainIdx = training(cv);  % Indices for training set
    testIdx = test(cv);       % Indices for testing set
    
    % Training set
    trainData = inputs(trainIdx, :);
    trainLabels = categorical(labels(trainIdx));  % Convert to categorical array
    
    % Testing set
    testData = inputs(testIdx, :);
    testLabels = categorical(labels(testIdx));    % Convert to categorical array
    
    % Handle class imbalance
    classWeights = zeros(size(trainLabels));
    numR = sum(trainLabels == 'R');    % Count of 'R' (Responder)
    numNR = sum(trainLabels == 'NR');  % Count of 'NR' (Non-Responder)
    
    classWeights(trainLabels == 'R') = numel(trainLabels) / (numR);
    classWeights(trainLabels == 'NR') = numel(trainLabels) / (numNR);
    
    % Train the model
    Model = fitcensemble(trainData, trainLabels, 'Method', 'Bag', 'Weights', classWeights);
    
    % Test the classifier
    [predictedLabels, scores] = predict(Model, testData);
    
    % Extract the scores for the positive class ('R')
    positive_class = 'R';
    [~, scoreCol] = ismember(positive_class, Model.ClassNames);  % Find the column index of 'R'
    
    % Step 6: Compute the ROC curve
    % Convert test labels to numeric or logical format
    testLabelsBinary = (testLabels == 'R');  % True if 'R', False otherwise
    
    % Generate ROC curve
    [X, Y, T, AUC] = perfcurve(testLabelsBinary, scores(:, scoreCol), true);
    
    % Step 7: Plot the ROC curve
    plot(X, Y, 'LineWidth', 2, 'Color', colors(comb_idx, :));  % Plot in the same figure
    
    % Construct the legend entry as "Feature1 + Feature2 + ..., AUC = %.2f"
    feature_names_str = strjoin(selected_feature_names, ' + ');
    legendEntries{comb_idx} = sprintf('%s, AUC = %.2f', feature_names_str, AUC);
    
    % Print out AUC for this combination
    fprintf('Combination %d: Selected Features: %s | AUC = %.2f\n', comb_idx, feature_names_str, AUC);
    
end

% Add labels, title, and legend to the ROC plot
xlabel('False Positive Rate');
ylabel('True Positive Rate');
title('ROC Curves for Double Marker');
legend(legendEntries, 'Location', 'best', 'Interpreter', 'none','Location','southoutside');  % Add legend for all feature combinations
grid on;

hold off;

%%
close all;
clear all;

% Load the data
load('QSPIO-HCC/simulation_results/cabo/simulation_result.mat');
plaus_index = params_out.iPatientPlaus;

% Get the number of patients and data size
num_patients = length(plaus_index);
num_features = size(simDataPSApost(plaus_index(1)).simData.Data, 2);
feature_names = simDataPSApost(plaus_index(1)).simData.DataNames;  % 24x1 cell array of feature names

% Define the feature names you want to analyze
feature_combinations = {'CD8FoxP3ratio_T', 'Teff_density', 'CAF_density', 'ECM_density', 'MDSC_density', 'TGFb'};

% Find the indices of the selected feature names
[~, selected_feature_indices] = ismember(feature_combinations, feature_names);

% Check for missing features (i.e., ones not found in feature_names)
missing_features = selected_feature_indices == 0;
if any(missing_features)
    fprintf('Warning: The following features were not found:\n');
    disp(feature_combinations(missing_features));
    % Remove missing indices to proceed without them
    selected_feature_indices(missing_features) = [];
    feature_combinations(missing_features) = [];
end

% Initialize a cell array to hold the combined data (labels + selected features)
combined_data = cell(num_patients, length(selected_feature_indices) + 1);  % Adjust for selected features

% Fill the cell array with labels and selected data
for i = 1:num_patients
    % Map 'SD' and 'PD' to 'NR', and 'CR/PR' to 'R'
    if any(strcmp(params_out.RECIST(plaus_index(i)), {'SD', 'PD'}))
        combined_data{i, 1} = 'NR';  % Non-Responder
    else
        combined_data{i, 1} = 'R';  % Responder
    end
    combined_data(i, 2:end) = num2cell(simDataPSApost(plaus_index(i)).simData.Data(1, selected_feature_indices));
end

% Step 1: Extract labels and inputs from combined data
labels = combined_data(:, 1);  % Extract labels (first column)
inputs = cell2mat(combined_data(:, 2:end));  % Extract inputs (convert cell array to numeric matrix)

% Ensure that labels are character arrays or strings
labels = cellfun(@char, labels, 'UniformOutput', false);  % Convert all elements in 'labels' to character arrays

% Assign numeric group labels for NR (1) and R (2)
G = strcmp(labels, 'R') + 1;  % 1 = NR, 2 = R

% Step 2: Define colors for NR and R categories
category_colors = [0.93 0.69 0.13;0.3 0.75 0.93];  % Define colors for 'NR' and 'R'

% Create the figure and loop through each feature
figure;

for feature_idx = 1:length(feature_combinations)
    subplot(2, ceil(length(feature_combinations) / 2), feature_idx); % Create subplots for each feature
    feature_data = inputs(:, feature_idx);  % Extract feature data
    
    % Create x-axis positions for NR and R
    x_NR = ones(sum(G == 1), 1) * (feature_idx - 0.3);  % Increase offset for NR
    x_R = ones(sum(G == 2), 1) * (feature_idx + 0.3);   % Increase offset for R
    
    % Plot NR data with boxchart
    boxchart(x_NR, feature_data(G == 1), 'BoxFaceColor', category_colors(1,:), 'MarkerStyle', 'none');
    hold on;
    % Plot R data with boxchart
    boxchart(x_R, feature_data(G == 2), 'BoxFaceColor', category_colors(2,:), 'MarkerStyle', 'none');
    
    % Assign NR and R data separately
    NR_data = feature_data(G == 1);  % Data for Non-Responders
    R_data = feature_data(G == 2);   % Data for Responders
    
    % Step 3: Compute outliers
    % NR group outliers
    Q1_NR = quantile(NR_data, 0.25);
    Q3_NR = quantile(NR_data, 0.75);
    IQR_NR = Q3_NR - Q1_NR;
    lower_bound_NR = Q1_NR - 1.5 * IQR_NR;
    upper_bound_NR = Q3_NR + 1.5 * IQR_NR;
    outliers_NR = NR_data(NR_data < lower_bound_NR | NR_data > upper_bound_NR);
    % Plot outliers for NR
    plot(x_NR(NR_data < lower_bound_NR | NR_data > upper_bound_NR), outliers_NR, 'k.');

    % R group outliers
    Q1_R = quantile(R_data, 0.25);
    Q3_R = quantile(R_data, 0.75);
    IQR_R = Q3_R - Q1_R;
    lower_bound_R = Q1_R - 1.5 * IQR_R;
    upper_bound_R = Q3_R + 1.5 * IQR_R;
    outliers_R = R_data(R_data < lower_bound_R | R_data > upper_bound_R);
    % Plot outliers for R
    plot(x_R(R_data < lower_bound_R | R_data > upper_bound_R), outliers_R, 'k.');
    
    % Perform a statistical test (Wilcoxon rank-sum test in this case)
    [p, ~] = ranksum(NR_data, R_data);  % Non-parametric test for differences between NR and R
    
    % Adjust y-limits to make space for p-value
    ylim([min(feature_data) max(feature_data) * 1.3]);  % Add buffer to the upper y-limit
    
    % Display the p-value on the plot, 15% above the max data point
    text(feature_idx, max(feature_data) * 1.15, sprintf('p = %.2e', p), 'HorizontalAlignment', 'center');
    
    % Set x-ticks and labels
    ax = gca;
    ax.XTick = [feature_idx - 0.3, feature_idx + 0.3];
    ax.XTickLabel = {'NR', 'R'};
    title(feature_combinations(feature_idx), 'Interpreter','none')
end

