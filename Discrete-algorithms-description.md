# Библиотека дискретных алгоритмов шумоподавления аддитивных стационарных и нестационарных шумов.
## Алгоритмы
* [Spectral Subtraction](#spectral-subtraction)
* [Adaptive Filter](#adaptive-filter)
* [LogMMSE](#logMMSE)

## Spectral Subtraction
Алгоритм подавления стационарных аддитивных шумов.\
_**Стационарные**_ (белые) шумы характеризуются постоянством средних параметров (интенсивности, распределения интенсивности по спектру, автокорреляционной функции).\
_**Аддитивность**_ шума означает, что шум суммируется с "чистым" сигналом y[t] и не зависит от него:

<p align="center"> 
   <img src="http://latex.codecogs.com/gif.latex?x[t]%20=%20y[t]%20+%20noise[t]" border="0"/>
</p>

Алгоритм:
1) Разложим исходный сигнал <img src="http://latex.codecogs.com/gif.latex?%20x[t]%20"/> и сигнал шума <img src="http://latex.codecogs.com/gif.latex?%20noise[t]%20"/> с помощью кратковременного (оконного) преобразования Фурье (STFT), компактно локализующего энергию сигнала.\
Получим <img src="http://latex.codecogs.com/gif.latex?\hat{x}[f, t]=stft(x[t])"/> и <img src="http://latex.codecogs.com/gif.latex?\hat{noise}[f, t]=stft(noise[t])"/> - комплексные матрицы коэффициентов STFT.\
Заметим, что из свойств коэффициентов ряда Фурье следует:
* Амплитудный спектр сигнала - модуль коэффициентов <img src="http://latex.codecogs.com/gif.latex?x_{a}[f, t] = abs(\hat{x}[f, t])"/> 
* Фазовый спектр сигнала - аргумент коэффициентов <img src="http://latex.codecogs.com/gif.latex?x_{ph}[f, t] = angle(\hat{x}[f, t])"/> 
2) Составим вычитаемый слепок шума <img src="http://latex.codecogs.com/gif.latex?%20footprint[f]%20"/>. Слепок шума получается усреднением по времени амплитуд спектра, взятых из заранее подготовленного участка шума, не содержащего полезного сигнала. <p align="center"> <img src="http://latex.codecogs.com/gif.latex? footprint[f]=\frac{\sum\limits_{t=1}^{K}abs(\hat{noise}[f, t])}{K}">\
<img src="http://latex.codecogs.com/gif.latex?f"/> – индекс преобразования Фурье,соответствующий частоте,\
<img src="http://latex.codecogs.com/gif.latex?t"/> – номер текущего STFT окна,\
<img src="http://latex.codecogs.com/gif.latex?K"/> – количество окон в участке с шумом </p>
3) Чтобы получить амплитудный спектр "чистого" сигнала, вычтем слепок шума из амплитудного спектра исходного сигнала по формуле: <p align="center"> <img src="http://latex.codecogs.com/gif.latex? y_a[f,t]=max(0, x_a[f,t]-footprint[f])">\
<img src="http://latex.codecogs.com/gif.latex?x_a[f,t]"/> и <img src="http://latex.codecogs.com/gif.latex?y_a[f,t]"/> – амплитудные спектры исходного(зашумленного) и "чиcтого" сигнала соответственно,\
<img src="http://latex.codecogs.com/gif.latex?k"/> – коэффициент подавления</p>
4) Сделаем обратное SFTF преобразование "очищенной" комплексной матрицы исходного сигнала, получим "чиcтый" сигнал <p align="center"> <img src="http://latex.codecogs.com/gif.latex?y[f, t] = istft(y_a[f,t]e^{i%20x_{ph}[f, t]})"/>\
<img src="http://latex.codecogs.com/gif.latex?x_{ph}[f,t]"/> – фазовый спектр исходного сигнала </p>
![sss](https://user-images.githubusercontent.com/31625351/69008697-920b2080-095e-11ea-86cf-9cd4d52fa81b.png)
![ssa](https://user-images.githubusercontent.com/31625351/69008729-f201c700-095e-11ea-8da2-013b9f8e4698.png)
## Adaptive Filter
Адаптивный фильтр - система с линейным фильтром, имеющим передаточную функцию, контролируемую переменными параметрами и средствами для установки этих параметров согласно оптимизационному алгоритму. Чтобы построить алгоритм адаптивной фильтрации, нужно выбрать хороший оптимизационный алгоритм.

![scheme](https://user-images.githubusercontent.com/31625351/69008272-b0bae880-0959-11ea-96b0-839ecbb9cd47.png)

Идея адаптивного фильтра с замкнутой петлёй заключается в том, что переменный фильтр настраивается, пока ошибка(разница между выходом фильтра и желаемым сигналом) не станет минимальной.
* LMS - алгоритм шумоподавления, минимизирующий среднеквадратичную ошибку. Алгоритм выполняет оконный проход по входному сигналу, насчитывая коэффициенты таким образом, чтобы домножение на коэффициенты минимизировало среднеквадратичную ошибку между входным сигналом и сигналом шума. 
Будем использовать обозначения из схемы выше.\
Пусть:\
 <img src="http://latex.codecogs.com/gif.latex?p"/> - размер фильтра\
 <img src="http://latex.codecogs.com/gif.latex?\mu"/> - коэффициент скорости обучения\
Тогда на <img src="http://latex.codecogs.com/gif.latex?p"/>-том шаге алгоритма:\
<img src="http://latex.codecogs.com/gif.latex?X[n]=(x_{i}...x_{i-p+1})^{T}"/>\
<img src="http://latex.codecogs.com/gif.latex?W[n]=(w_{i}...w_{p})^{T}"/>\
<img src="http://latex.codecogs.com/gif.latex?e[n]=d[n]-W[n]*X[n]"/>\
<img src="http://latex.codecogs.com/gif.latex?W[n+1]=W[n]-\mu*e[n]*X[n]"/>\
Подробное доказательство [LMS](https://en.wikipedia.org/wiki/Least_mean_squares_filter)\
![lms](https://user-images.githubusercontent.com/31625351/69008652-05f8f900-095e-11ea-9433-3df3c19648a9.png)
