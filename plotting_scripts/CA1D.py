import matplotlib.pyplot as plt
import numpy as np
import time

#==============================================================================
def rule_index(triplet):
    L, C, R = triplet
    index = 7 - (4*L + 2*C + R)
    return int(index)
#==============================================================================
def CA_run(initial_state, n_steps, rule_number):
    rule_string = np.binary_repr(rule_number, 8)
    rule = np.array([int(bit) for bit in rule_string])

    m_cells = len(initial_state)
    CA_run = np.zeros((n_steps, m_cells))
    CA_run[0, :] = initial_state

    for step in range(1, n_steps):
        all_triplets = np.stack(
            [
                np.roll(CA_run[step - 1, :], 1),
                CA_run[step - 1, :],
                np.roll(CA_run[step - 1, :], -1),
            ]
        )
        CA_run[step, :] = rule[np.apply_along_axis(rule_index, 0, all_triplets)]

    return CA_run
#==============================================================================
def plot_CA_class(rule_list, class_label):
    rng = np.random.RandomState(seed=0)
    fig, axs = plt.subplots(1, len(rule_list),figsize=(10, 3.5), constrained_layout=True)
    initial = rng.randint(0, 2, 100)

    for i, ax in enumerate(axs.ravel()):
        data = CA_run(initial, 100, rule_list[i])
        ax.set_title(f'Rule {rule_list[i]}')
        ax.matshow(data)
        ax.axis(False)

    fig.suptitle(class_label, fontsize=16)

    return fig, ax
#==============================================================================

plt.rcParams['image.cmap'] = 'binary'

#rng = np.random.RandomState(0)
#data = CA_run(rng.randint(0, 2, 300), 150, 30)

#fig, ax = plt.subplots(figsize=(16, 9))
#ax.matshow(data)
#ax.axis(False);

start_time = time.perf_counter() # Use perf_counter for higher precision

initial = np.zeros(300)
initial[300//2] = 1
data = CA_run(initial, 151, 30)

end_time = time.perf_counter()
elapsed_time = end_time - start_time
print(f"Execution time: {elapsed_time:.4f} seconds")

print(data.shape)

fig, ax = plt.subplots(figsize=(10, 5))
ax.matshow(data)
ax.axis(False);

plt.show()