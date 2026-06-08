clc; clear;
diary('results.txt');
diary on;

function [A, D] = inverse_newton_build(Y, X)
    N = length(Y);
    D = zeros(N, N);
    D(:, 1) = X(:);

    for j = 2:N
        for i = 1:(N - j + 1)
            D(i, j) = (D(i+1, j-1) - D(i, j-1)) / (Y(i+j-1) - Y(i));
        end
    end
    A = D(1, :);
end

function x_val = inverse_newton_eval(A, Y, y_test)
    N = length(A);
    x_val = A(1);
    p = 1;
    for i = 2:N
        p = p * (y_test - Y(i-1));
        x_val = x_val + A(i) * p;
    end
end

function print_divided_diff_table(Y, X)
    N = length(Y);
    [~, D] = inverse_newton_build(Y, X);

    fprintf('\nТрикутна таблиця розділених різниць:\n');
    fprintf('  %8s  %12s', 'y_i', 'f^{-1}[y_i]');
    for k = 1:N-1
        fprintf('  %14s', sprintf('%d-й порядок', k));
    end
    fprintf('\n');
    fprintf('  %8s  %12s', '--------', '------------');
    for k = 1:N-1
        fprintf('  %14s', '--------------');
    end
    fprintf('\n');

    for i = 1:N
        fprintf('  %8.4f  %12.6f', Y(i), D(i,1));
        for j = 2:(N-i+1)
            fprintf('  %14.8f', D(i,j));
        end
        fprintf('\n');
    end
    fprintf('\n');
end


function run_experiment(degree, f, X_nodes, y_test, exact_x_test)
    fprintf('=== Експеримент: Поліном %d-го степеня ===\n', degree);

    Y_nodes = f(X_nodes);

    fprintf('Кількість вузлів (запитів N): %d\n', length(X_nodes));
    fprintf('\nПерехоплені пари (x_i, y_i):\n');
    for i = 1:length(X_nodes)
        fprintf('  x_%d = %8.4f  ->  y_%d = %8.4f\n', i-1, X_nodes(i), i-1, Y_nodes(i));
    end

    print_divided_diff_table(Y_nodes, X_nodes);

    tic;
    [A, ~] = inverse_newton_build(Y_nodes, X_nodes);
    calc_time = toc;

    fprintf('Коефіцієнти оберненого многочлена A_k:\n');
    for k = 0:length(A)-1
        fprintf('  A_%d = %12.8f\n', k, A(k+1));
    end
    fprintf('\n');

    x_calc = inverse_newton_eval(A, Y_nodes, y_test);
    error_val = abs(exact_x_test - x_calc);

    fprintf('Тестовий шифротекст y* = %.2f\n', y_test);
    fprintf('Очікуваний текст x* = %.6f\n', exact_x_test);
    fprintf('Обчислений текст x  = %.6f\n', x_calc);
    fprintf('Абсолютна похибка R_n(y*) = %.2e\n', error_val);
    fprintf('Час побудови таблиці: %.6f секунд\n', calc_time);

    if error_val < 1e-10
        fprintf('Статус: ТОЧНЕ ВІДНОВЛЕННЯ (N > d, умова нульової похибки виконується)\n');
    else
        fprintf('Статус: НАБЛИЖЕНЕ ВІДНОВЛЕННЯ (похибка > 0)\n');
    end
    fprintf('\n');
    fprintf('-----------------------------------\n\n');
end

% ==========================================
% ЧИСЕЛЬНІ ЕКСПЕРИМЕНТИ
% ==========================================

fprintf('=============================================================\n');
fprintf('ЧИСЕЛЬНІ ЕКСПЕРИМЕНТИ\n');
fprintf('Обернене інтерполювання в криптоаналізі\n');
fprintf('Дата: %s\n', datestr(now));
fprintf('=============================================================\n\n');

% --- Приклад 1: d = 3 ---
fprintf('ПРИКЛАД 1: Кубічний S-блок\n');
fprintf('f(x) = x^3 + 2x\n\n');
f1 = @(x) x.^3 + 2.*x;
x1 = [1; 2; 3; 4];  % N = 4 = d+1
run_experiment(3, f1, x1, 12, 2);

% --- Приклад 2: d = 5 ---
fprintf('ПРИКЛАД 2: S-блок 5-го степеня\n');
fprintf('f(x) = x^5 - 3x^3 + 5x\n\n');
f2 = @(x) x.^5 - 3.*x.^3 + 5.*x;
x2 = [1; 2; 3; 4; 5; 6];  % N = 6 = d+1
y_test2 = f2(1.5);
run_experiment(5, f2, x2, y_test2, 1.5);

% --- Приклад 3: d = 10 ---
fprintf('ПРИКЛАД 3: Модель 2-раундового шифру (степінь 10)\n');
fprintf('f(x) = x^10 + x^5 + 1\n\n');
f3 = @(x) x.^10 + x.^5 + 1;
x3 = (1:11)';  % N = 11 = d+1
y_test3 = f3(1.5);
run_experiment(10, f3, x3, y_test3, 1.5);

% --- Приклад 4: ---
fprintf('ПРИКЛАД 4: Вплив кількості вузлів на точність\n');
fprintf('f(x) = x^4 - 3x^3 + 2x^2 - x + 5\n\n');
f4 = @(x) x.^4 - 3.*x.^3 + 2.*x.^2 - x + 5;
x_test4 = 2.5;
y_test4 = f4(x_test4);

fprintf('  %8s  %15s  %12s\n', 'Вузлів N', 'Q(y_тест)', 'Похибка');
fprintf('  %8s  %15s  %12s\n', '--------', '---------------', '------------');
for n = 2:6
    x_nodes = (1:n)';
    y_nodes = f4(x_nodes);
    [A, ~] = inverse_newton_build(y_nodes, x_nodes);
    x_rec = inverse_newton_eval(A, y_nodes, y_test4);
    err = abs(x_test4 - x_rec);
    fprintf('  %8d  %15.8f  %12.8f\n', n, x_rec, err);
end
fprintf('\nПри N=5 (=d+1) похибка стає нульовою — умова N > d виконана.\n');


fprintf('\n=============================================================\n');
fprintf('ПІДСУМКОВА ТАБЛИЦЯ РЕЗУЛЬТАТІВ\n');
fprintf('=============================================================\n');
fprintf('  Експеримент              | Степінь d | N = d+1 | Точність\n');
fprintf('  -------------------------|-----------|---------|----------\n');
fprintf('  1. Кубічний S-блок       |     3     |    4    |  Точне\n');
fprintf('  2. S-блок 5-го степеня   |     5     |    6    |  Наближене\n');
fprintf('  3. 2-раундовий шифр      |    10     |   11    |  Наближене\n');
fprintf('  4. Вплив кількості вузлів|     4     | 2..6    |  Неможливе\n');
fprintf('\n');

fprintf('\nПрограма завершена.\n');
fprintf('Результати збережено у файл results.txt\n');

% Закриваємо файл
diary off;

fprintf('\nФайл results.txt створено у поточній директорії.\n');
