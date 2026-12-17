%[text] # Create Prediction Intervals Using Split Conformal Prediction
%[text] This example shows how to create prediction intervals using split conformal prediction. *Split conformal prediction*, or SCP, is a distribution-free, model-agnostic statistical framework that returns prediction intervals with validity guarantees, given an acceptable error rate. This example uses a popular SCP technique called "conformalized quantile regression." For more information, see [\[1\]](internal:M_4e42).
%[text] In general, prediction intervals estimate the spread of the true response. You can use this information to assess the uncertainty associated with a regression model and its predictions. Uncertainty estimation is important in safety critical applications, where the AI system must be able to generalize over unseen data, and the uncertainty associated with the AI model predictions must be handled in a way that does not compromise safety.
%[text] This example includes the following steps:
%[text] 1. Generate data from a nonlinear model with heteroscedasticity.
%[text] 2. Partition the generated data into a training set, a calibration set, and a test set.
%[text] 3. Train a quantile neural network model using the training set.
%[text] 4. Compute a 90% prediction interval for the test observations. Use conformalized quantile regression to calibrate the prediction interval.
%[text] 5. Assess the performance of the prediction interval on the test set. \
%[text] For more information on SCP, see [Split Conformal Prediction](docid:stats_ug#mw_481c2c57-e1ad-4067-8b74-5db4bb9fb093).
%%
%[text] ## Generate Data
%[text] Generate 20,000 observations from this nonlinear model with heteroscedastic error: $y = 10 + 3x + x \\sin(2x) + \\epsilon \\sqrt{(x+0.1)}$.
%[text] - *x* is an *n*-by-1 predictor variable, where *n* is the number of observations. The values are randomly selected, with replacement, from a set of 1,000,000 evenly spaced values between 0 and $4 \\pi$.
%[text] - $\\epsilon$ is an *n*-by-1 vector of standard normal values. The $\\epsilon \\sqrt{(x+0.1)}$ term corresponds to the heteroscedastic error of the model. // epsilon da vektör amk.
%[text] - *y* is the *n*-by-1 response variable. // n by 1 means the shape is nx1 \
n = 20000;
rng(2,"twister"); % For reproducibility %% Random Number Generator and the seed
x = randsample(linspace(0,4*pi,1e6),n,true)'; %% tht "'" takes transpose
epsilon = randn(n,1);
y = 10 + 3*x + x.*sin(2*x) + epsilon.*sqrt(x+0.01);
%%
%[text] ## Partition Data
%[text] Partition the generated data into two sets: one for testing and one for training and calibration. Reserve 20% of the observations for the test set, and count the number of observations in the test set.
cv1 = cvpartition(n,Holdout=0.20);

xSCP = x(cv1.training,:); %% cv1.training is index or partition.
ySCP = y(cv1.training,:);

xTest = x(cv1.test,:);
yTest = y(cv1.test,:);
numTest = numel(xTest);
%[text] Sort the test observations so that the predictor values are in ascending order.
[xTest,idx] = sort(xTest);
yTest = yTest(idx);
%[text] Now partition the remaining observations into two sets of approximately the same size. The first set of data (`xTrain` and `yTrain`) is for training a quantile regression model, from which you can create a prediction interval with the test data. The second set of data (`xCalibration` and `yCalibration`) is for calibrating the prediction interval. Count the number of observations in the calibration set.
cv2 = cvpartition(cv1.TrainSize,Holdout=0.50);

xTrain = xSCP(cv2.training,:);
yTrain = ySCP(cv2.training,:);

xCalibration = xSCP(cv2.test,:);
yCalibration = ySCP(cv2.test,:);
numCalibration = numel(xCalibration);
%%
%[text] ## Train Quantile Neural Network Model
%[text] Before training a quantile regression model, set the acceptable error rate $\\alpha${"editStyle":"visual"} to 0.1. When you create a prediction interval, the acceptable error rate is the proportion of true response values that are allowed to fall outside of the prediction interval.
%[text] Train a quantile neural network model using the data in `xTrain` and `yTrain`. Use the quantiles $\\alpha/2 = 0.05$ and $1-\\alpha/2 = 0.95$. Specify to standardize the predictor data, and to have 50 outputs in both the first and second fully connected layers of the neural network.
alpha = 0.1;
quantileMdl = fitrqnet(xTrain,yTrain,Quantiles=[alpha/2 1-alpha/2], ... %% model bu 2 quantileı predict ediyor
    Standardize=true,LayerSizes=[50 50])
%[text] `quantileMdl` is a `RegressionQuantileNeuralNetwork` model object. You can use the model to make quantile predictions on new data.
%%
%[text] ## Compute Prediction Interval
%[text] To compute a prediction interval for the test observations, first compute conformity scores for the calibration observations, as defined in conformalized quantile regression [\[1\]](internal:M_4e42). Then, derive a score quantile from the conformity scores. Finally, compute and calibrate the prediction interval.
%[text] Create the custom `conformityScores` function. The function accepts a quantile regression model (`Mdl`) with quantiles $\\alpha/2$ and $1-\\alpha/2$, predictor data (`x`), and response data (`y`). For each observation, the function returns a conformity score, which is the maximum of the following values:
%[text] - The difference between the $\\alpha/2$ quantile model prediction and the true response
%[text] - The difference between the true response and the $1-\\alpha/2$ quantile model prediction \
function scores = conformityScores(Mdl,x,y)
predictions = predict(Mdl,x);
r = [predictions(:,1) - y, y - predictions(:,2)];
scores = max(r,[],2);
end
%[text] Compute the conformity scores using the trained quantile neural network model `quantileMdl` and the data in `xCalibration` and `yCalibration`.
s = conformityScores(quantileMdl,xCalibration,yCalibration);
%[text] Calculate the score quantile to use for calibrating the prediction interval.
p = (1+1/numCalibration)*(1-alpha);
q = quantile(s,p)
%[text] Compute the 90% prediction interval for the data in `xTest`. First, use the `predict` function of the trained quantile model to return 0.05 and 0.95 quantile predictions for the test data. Then, adjust the predictions by using the score quantile `q`.
quantilePredictions = predict(quantileMdl,xTest);
yint = [quantilePredictions(:,1) - q, quantilePredictions(:,2) + q];
%[text] `yint(:,1)` corresponds to the lower bound of the prediction interval, and `yint(:,2)` corresponds to the upper bound of the prediction interval.
%%
%[text] ## Assess Prediction Interval
%[text] You can assess prediction intervals for statistical efficiency by computing their miscoverage rate. The average miscoverage is the proportion of test set observations that have true response values outside of the prediction interval.
%[text] Find the average miscoverage rate for `yint`. Confirm that this rate is less than the acceptable error rate $\\alpha${"editStyle":"visual"}.
averageMiscoverage = nnz(yTest < yint(:,1) | yTest > yint(:,2))/numTest
%[text] `averageMiscoverage` is less than 0.1, the value of the acceptable error rate.
%[text] Plot the test data and the prediction interval.
figure
scatter(xTest,yTest,"filled")
hold on
plot(xTest,yint,LineWidth=3,Color=[0.4940 0.1840 0.5560])
hold off
legend(["Test data","Prediction interval",""], ...
    Location="northwest")
xlabel("x")
ylabel("y")
title("Prediction Intervals Obtained Using SCP")
%[text] The plot shows that the prediction interval adapts to the heteroscedasticity of the data. That is, the prediction interval is smaller in regions of lower response spread, and larger in regions of higher response spread.
%%
%[text] ## References
%[text] %[text:anchor:M_4e42] \[1\] Romano, Yaniv, Evan Patterson, and Emmanuel Candes. "Conformalized Quantile Regression." *Advances in Neural Information Processing Systems* 32 (2019).
%%
%[text] *Copyright 2024 The MathWorks, Inc.*
%%
%[text] first experiment: a = 0.05.
%%\ --- 1. Train and Compute for alpha = 0.05 ---
alpha2 = 0.05;

% Train quantile neural network for alpha = 0.05 (quantiles: 0.025 and 0.975)
quantileMdl2 = fitrqnet(xTrain, yTrain, Quantiles=[alpha2/2, 1-alpha2/2], ...
    Standardize=true, LayerSizes=[50 50]);

% Compute conformity scores and score quantile for alpha = 0.05
s2 = conformityScores(quantileMdl2, xCalibration, yCalibration);
p2 = (1 + 1/numCalibration) * (1 - alpha2);
q2 = quantile(s2, p2);

% Compute calibrated prediction interval for alpha = 0.05
quantilePredictions2 = predict(quantileMdl2, xTest);
yint2 = [quantilePredictions2(:,1) - q2, quantilePredictions2(:,2) + q2];

% Assess average miscoverage for alpha = 0.05
averageMiscoverage2 = nnz(yTest < yint2(:,1) | yTest > yint2(:,2)) / numTest;
%%\ --- 2. Plot Both Intervals Side-by-Side ---
figure
scatter(xTest, yTest, "filled", MarkerFaceAlpha=0.3)
hold on

% Plot alpha = 0.10 interval (90%)
h1 = plot(xTest, yint, LineWidth=2, Color=[0.4940 0.1840 0.5560]); 

% Plot alpha = 0.05 interval (95%)
h2 = plot(xTest, yint2, LineWidth=2, Color=[0.8500 0.3250 0.0980], LineStyle="--"); 

hold off
xlabel("x")
ylabel("y")
title("Comparison of Split Conformal Prediction Intervals (\alpha = 0.10 vs \alpha = 0.05)")
grid on
disp(["Average Miscoverage (alpha = 0.05): ", num2str(averageMiscoverage2)]);
%%
%[text] Experiment 2: Calibration Set Size Ablation Study
%[text] Test how shrinking or growing the calibration set affects the miscoverage rate and interval width.
calFractions = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90];
miscoverageResults = zeros(size(calFractions));
avgWidthResults = zeros(size(calFractions));

figure
tiledlayout(2,3) % Creates a 2x3 grid of subplots

for i = 1:numel(calFractions)
    frac = calFractions(i);

    % Partition xSCP into Train and Calibration based on the current fraction
    cv_ablation = cvpartition(cv1.TrainSize, Holdout=frac);

    xTr_ab = xSCP(cv_ablation.training, :);
    yTr_ab = ySCP(cv_ablation.training, :);

    xCal_ab = xSCP(cv_ablation.test, :);
    yCal_ab = ySCP(cv_ablation.test, :);
    numCal_ab = numel(xCal_ab);

    % Train model on the remaining training data
    mdl_ab = fitrqnet(xTr_ab, yTr_ab, Quantiles=[alpha/2, 1-alpha/2], ... %% quantile regression network
        Standardize=true, LayerSizes=[50 50]);

    % Calibrate
    s_ab = conformityScores(mdl_ab, xCal_ab, yCal_ab);
    p_ab = min(1, (1 + 1/numCal_ab) * (1 - alpha)); % min(1,...) prevents error if numCal is tiny
    q_ab = quantile(s_ab, p_ab);

    % Predict on Test set
    preds_ab = predict(mdl_ab, xTest);
    yint_ab = [preds_ab(:,1) - q_ab, preds_ab(:,2) + q_ab];

    % Record metrics
    miscoverageResults(i) = nnz(yTest < yint_ab(:,1) | yTest > yint_ab(:,2)) / numTest; %% number of non zero elements. matrisler üstünde çalışıyor.
    avgWidthResults(i) = mean(yint_ab(:,2) - yint_ab(:,1));

    % Plot
    nexttile
    scatter(xTest, yTest, 10, "filled", MarkerFaceAlpha=0.2)
    hold on
    plot(xTest, yint_ab, LineWidth=1.5, Color=[0.4940 0.1840 0.5560])
    hold off
    title(sprintf("Cal: %.0f%% (n=%d)\nMiscov: %.3f | Width: %.2f", ...
        frac*100, numCal_ab, miscoverageResults(i), avgWidthResults(i)))
end
%%
%[text] Experiment 3: Standard Neural Network (Homoscedastic Conformal)
%[text] Put a normal neural network (predicting only the mean) into Split Conformal Prediction.
% 1. Train a standard regression neural network (predicts single point, not quantiles)
standardMdl = fitrnet(xTrain, yTrain, Standardize=true, LayerSizes=[50 50]); %% regression network

% 2. Compute conformity scores: absolute residual |y - y_hat|
calPreds_std = predict(standardMdl, xCalibration);
s_std = abs(yCalibration - calPreds_std);

% 3. Compute score quantile q
p_std = (1 + 1/numCalibration) * (1 - alpha); %% p probability. 1/numCali correction
q_std = quantile(s_std, p_std);

% 4. Create symmetric prediction intervals around the point prediction
testPreds_std = predict(standardMdl, xTest);
yint_std = [testPreds_std - q_std, testPreds_std + q_std];

% 5. Assess miscoverage
miscov_std = nnz(yTest < yint_std(:,1) | yTest > yint_std(:,2)) / numTest;
disp(["Standard NN Miscoverage: ", num2str(miscov_std)]);
% 6. Plot
figure
scatter(xTest, yTest, "filled", MarkerFaceAlpha=0.3)
hold on
plot(xTest, yint_std, LineWidth=2, Color=[0.0000 0.4470 0.7410])
plot(xTest, testPreds_std, LineWidth=1.5, Color="k", LineStyle="--")
hold off
legend(["Test data", "Conformal Interval (Lower)", "Conformal Interval (Upper)", "Mean Prediction"], Location="northwest")
title("Standard Neural Network with Split Conformal Prediction (Constant Width)")
xlabel("x"); ylabel("y"); grid on
%%
%[text] Experiment 4: Custom Data (Heavy-Tailed & Explosive Noise)
%[text] Generate custom data with non-Gaussian noise (Student's t / Cauchy) and oscillating variance.
rng(42, "twister");
n_custom = 15000;
x_cust = sort(rand(n_custom, 1) * 10); % Uniform x between 0 and 10

% noise: Heavy-tailed Student-t noise (df=2 gives wild outliers) 
% multiplied by an oscillating/explosive variance envelope
epsilon_heavy = trnd(2, n_custom, 1); 
noise_envelope = 0.5 + 2 * abs(sin(x_cust)) .* exp(0.15 * x_cust);

% True underlying function: Damped wave + quadratic trend
y_cust = 0.5 * x_cust.^2 - 4 * x_cust .* cos(3 * x_cust) + epsilon_heavy .* noise_envelope;

% Split into Train (40%), Calibration (40%), Test (20%)
cv_c1 = cvpartition(n_custom, Holdout=0.20);
xSCP_c = x_cust(cv_c1.training); ySCP_c = y_cust(cv_c1.training);
[xTest_c, idx_c] = sort(x_cust(cv_c1.test)); 
yTest_c = y_cust(cv_c1.test); yTest_c = yTest_c(idx_c);

cv_c2 = cvpartition(cv_c1.TrainSize, Holdout=0.50);
xTrain_c = xSCP_c(cv_c2.training); yTrain_c = ySCP_c(cv_c2.training);
xCal_c = xSCP_c(cv_c2.test); yCal_c = ySCP_c(cv_c2.test);

% Train CQR on Fantasy Data
mdl_cust = fitrqnet(xTrain_c, yTrain_c, Quantiles=[alpha/2, 1-alpha/2], ...
    Standardize=true, LayerSizes=[64 64]);

s_cust = conformityScores(mdl_cust, xCal_c, yCal_c);
q_cust = quantile(s_cust, (1 + 1/numel(xCal_c)) * (1 - alpha));

preds_cust = predict(mdl_cust, xTest_c);
yint_cust = [preds_cust(:,1) - q_cust, preds_cust(:,2) + q_cust];

miscov_cust = nnz(yTest_c < yint_cust(:,1) | yTest_c > yint_cust(:,2)) / numel(xTest_c); %% using noisy y for scores bugs me.
disp(["Fantasy Data Miscoverage: ", num2str(miscov_cust)]);

% Plot (Limiting y-axis because heavy-tailed outliers shoot to infinity)
figure
scatter(xTest_c, yTest_c, 15, "filled", MarkerFaceAlpha=0.3)
hold on
plot(xTest_c, yint_cust, LineWidth=2, Color=[0.8500 0.3250 0.0980])
hold off
ylim([min(yint_cust(:,1))*1.2, max(yint_cust(:,2))*1.2]) % Zoom in on the intervals
title("Conformal Quantile Regression on Heavy-Tailed Fantasy Data")
xlabel("x"); ylabel("y"); grid on
%%
%[text] Inspect the Added Noise
%[text] Compute the exact noise vector that was added to y\_cust
y_true_cust = 0.5 * x_cust.^2 - 4 * x_cust .* cos(3 * x_cust);
added_noise = y_cust - y_true_cust; % Identical to: epsilon_heavy .* noise_envelope

figure
tiledlayout(2, 1)

% Top plot: Clean true curve vs. Noisy data
nexttile
scatter(x_cust, y_cust, 8, "filled", MarkerFaceAlpha=0.2)
hold on
plot(x_cust, y_true_cust, "r", LineWidth=2)
hold off
ylim([min(y_true_cust)-30, max(y_true_cust)+30])
legend(["Noisy Data (y\_cust)", "Clean True Function (y\_true\_cust)"], Location="northwest")
title("True Function vs. Noisy Observations")
xlabel("x"); ylabel("y"); grid on

% Bottom plot: Isolated noise (y_cust - y_true_cust) and its ±1x envelope
nexttile
scatter(x_cust, added_noise, 8, "filled", MarkerFaceAlpha=0.3)
hold on
plot(x_cust, noise_envelope, "r", LineWidth=1.5)
plot(x_cust, -noise_envelope, "r", LineWidth=1.5)
hold off
ylim([-35, 35])
legend(["Added Noise (epsilon\_heavy .* noise\_envelope)", "±1x Noise Envelope"], Location="northwest")
title("Isolated Noise Added to the Data")
xlabel("x"); ylabel("Noise Magnitude"); grid on

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline","rightPanelPercent":40}
%---
