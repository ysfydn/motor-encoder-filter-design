%% prepare_data.m  -  extract the chosen experiment from the original spreadsheet
% Source : W. dos Reis, G. Couto, O. Morandin Jr., "Permanent Magnet Direct Current
%          Worm Geared Motor Data: Voltage, Current, and Speed", Mendeley Data, V2,
%          2021, doi:10.17632/2rkpsss6fd.2  (licence CC BY 4.0)
% Sheet  : SquareWave-MotorB  (0.25 Hz square-wave PWM, alternating direction,
%          no load, 10 repeated runs stacked in one table)
% Output : data/squarewave_motorB.csv  (only the columns used in the homework)
clear; clc;
src = fullfile('data','raw','MotorsData_rev.xlsx');
M = readmatrix(src, 'Sheet', 'SquareWave-MotorB', 'NumHeaderLines', 2);
M = M(~isnan(M(:,1)), :);
t_us = M(:,1);
run  = cumsum([1; diff(t_us) < 0]);          % time stamp restarts at every new run
T = table(run, t_us*1e-6, M(:,2), M(:,3), M(:,5), M(:,10), M(:,11), M(:,12), ...
    'VariableNames', {'run','time_s','encoderCount','velocity_rpm','current_A', ...
                      'motorVoltage_V','motorStatus','pwm'});
writetable(T, fullfile('data','squarewave_motorB.csv'));
fprintf('%d runs, %d samples written\n', max(run), height(T));
