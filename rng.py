import matplotlib.pyplot as plt
import numpy as np # importing relevant libraries for plotting

x, y = np.loadtxt( # reading data from the .txt file
    fname = 'uniform_distribution.txt',
    delimiter = ',',
    unpack = True
)

plt.plot( # plotting the data
    x,
    y,
    color = '#AA00FF',
    linewidth = 0.67
)

plt.title("Uniform Pseudo-random Number Distribution")
plt.xlabel("Value")
plt.ylabel("Probability")

plt.show()

x, y = np.loadtxt(
    fname = 'uniform_correlation.txt',
    delimiter = ',',
    unpack = True
)

plt.scatter(
    x,
    y,
    color = '#AA00FF',
    s = 4,
    linewidths = 0.67
)

plt.title("1st Return Plot of Uniformly Generated Numbers")
plt.xlabel("X")
plt.ylabel("X + 1")

plt.show()

x, y = np.loadtxt(
    fname = 'normal_distribution.txt',
    delimiter = ',',
    unpack = True
)

plt.plot(
    x,
    y,
    color = '#AA00FF',
    linewidth = 0.67
)

plt.title("Normal Pseudo-random Number Distribution")
plt.xlabel("Value")
plt.ylabel("Probability")

plt.show()