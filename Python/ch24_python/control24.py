"""Q-learning for a simulated instrument. States 0–4 measure increasing drift."""

import numpy as np

if __name__ == "__main__":
    rng = np.random.default_rng(114)
    Q = np.zeros((5, 2))
    count = np.zeros_like(Q)
    V = np.zeros(5)
    reward = np.c_[1 - 0.3 * np.arange(5), np.full(5, -0.2)]
    next_state = np.c_[[1, 2, 3, 4, 4], np.zeros(5, dtype=int)]
    gamma = 0.9
    for _ in range(500):
        V = (reward + gamma * V[next_state]).max(axis=1)
    for _ in range(40000):
        s, a = rng.integers([5, 2])
        count[s, a] += 1
        eta = count[s, a] ** (-0.55)
        Q[s, a] += eta * (reward[s, a] + gamma * Q[next_state[s, a]].max() - Q[s, a])
    print("V, Q(wait), Q(reset), action (1 wait, 2 reset)")
    print(np.c_[V, Q, Q.argmax(1) + 1])
    assert max(abs(V - Q.max(1))) < 0.001
