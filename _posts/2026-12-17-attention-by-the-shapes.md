---
layout: post
title: "Attention by the Shapes: A Friendly Guide to Q, K, V, O and Multi-Head Attention"
date: 2026-12-17
category: tutorial
comments: true
tags: [Transformer, Attention, LLM, deep-learning]
image: /figures/2026-12-17-attention-by-the-shapes/figure2-multi-head.jpg
---

![Multi-head attention, read from bottom to top](/figures/2026-12-17-attention-by-the-shapes/figure2-multi-head.jpg)

Attention diagrams can look like a subway map: coloured boxes, stacked layers and arrows going everywhere. The good news is that you don't need to memorise the map. If you follow the **shape of each matrix** from stop to stop, the whole attention layer turns into a short recipe.

<!--more-->

In this post we will walk through one attention layer using a single four-word sentence, **"The class was about"**, and two figures from Stanford's CS329Z course. Read both figures **from bottom to top**, the same way the data flows.

## A picture to keep in mind: the meeting room

Before any maths, here is the analogy we will use throughout.

Imagine the four words sitting around a table in a meeting. Each word brings three things:

- **A question (Query):** "What am I looking for?" The word _about_ might be asking: "Who is the subject here?"
- **A name tag (Key):** "Here is what I can be matched on." _class_ wears a tag saying something like "noun, the thing being talked about".
- **A notebook (Value):** "If you decide to listen to me, this is what I will share."

Attention is simply the meeting: every word compares its question with everyone's name tag, decides how much to listen to each person, and then copies a weighted mix of their notebooks. That's it. The rest is bookkeeping, and the bookkeeping is all about shapes.

## How to read the figures

![Figure 1: A single-head attention layer](/figures/2026-12-17-attention-by-the-shapes/figure1-single-head.jpg)

_Figure 1: A single-head attention layer. Figure from Stanford CS329Z._

| In the figure                          | What it is                                                               |
| -------------------------------------- | ------------------------------------------------------------------------ |
| Rounded boxes with dots                | data: vectors and matrices that change with the input                    |
| Solid coloured blocks                  | learned weight matrices: W_Q (yellow), W_K (red), W_V (blue), W_O (pink) |
| Short rows of black dots next to a "+" | position vectors (bottom) or bias vectors (higher up)                    |
| Black staircase                        | the causal mask                                                          |

The block sizes are only illustrative, and so are the dots: 3 columns stand for $$d_k = 3$$, and "…" stands for the rest of a long vector of length $$d$$.

## The cast of symbols

| Symbol | Meaning                                       | In our pictures              |
| ------ | --------------------------------------------- | ---------------------------- |
| N      | number of tokens                              | 4                            |
| d      | model dimension (length of each token vector) | large                        |
| h      | number of attention heads                     | 1 in Figure 1, 3 in Figure 2 |
| d_k    | size of each query and key                    | 3                            |
| d_v    | size of each value                            | 3                            |

One rule does almost all the work. In a matrix multiplication, the inner sizes must match, and then they disappear:

$$
(a \times b) \cdot (b \times c) = (a \times c)
$$

Think of it as dominoes: the touching ends must match, and only the outer ends are left. Keep this rule in your pocket; we will use it at every step.

## Step 1. From words to the input matrix X

_Bottom of both figures._

Each word is looked up in an embedding table and becomes a vector of length $$d$$. A position vector of the same length is added, because attention on its own has no idea of word order. Without it, "dog bites man" and "man bites dog" would look the same to the meeting.

Stack the four vectors on top of each other and you get **X**, with shape $$N \times d$$: one row per token. In the figures, this is the matrix with four coloured rows (dark red, grey, green, orange).

Before attention, X passes through **Layer Norm**, which rescales each row on its own. The shape does not change.

> **Shape tracker:** X is $$4 \times d$$.

## Step 2. Q, K and V: three views of the same words

_The yellow, red and blue parts of the figures._

X is multiplied by three learned weight matrices:

$$
\begin{aligned}
Q &= \text{LayerNorm}(X)\, W_Q + b_Q && (N \times d)(d \times d_k) = N \times d_k \\
K &= \text{LayerNorm}(X)\, W_K + b_K && (N \times d)(d \times d_k) = N \times d_k \\
V &= \text{LayerNorm}(X)\, W_V + b_V && (N \times d)(d \times d_v) = N \times d_v
\end{aligned}
$$

These are the questions, name tags and notebooks from our meeting. They all come from the same X; they are just three different "lenses" on it.

A few details worth noticing:

- The figures draw $$K^\top$$ (K transposed). That is why the red matrix is $$3 \times 4$$ while Q and V are $$4 \times 3$$.
- The $$b$$ terms are small learned bias vectors. Some newer models drop them.
- **Weights versus data.** The W matrices are learned during training, and their size has nothing to do with the sentence: a 4-word or a 4,000-word input uses the same W. Q, K and V are computed fresh for each input and have one row per token.

> **Shape tracker:** $$4 \times d \;\rightarrow\;$$ Q, K, V are each $$4 \times 3$$.

## Step 3. Who listens to whom: scores, mask and softmax

_The orange matrices._

Now every word compares its question with every name tag:

$$
\text{scores} = \frac{Q K^\top}{\sqrt{d_k}} \qquad (N \times d_k)(d_k \times N) = N \times N
$$

Look at the dominoes: the $$d_k$$ in the middle disappears, and we are left with a $$4 \times 4$$ grid. Entry $$(i, j)$$ answers: "How well does word _i_'s question match word _j_'s name tag?"

### No peeking at the future

A language model's job is to guess the next word. If _was_ could look at _about_, that would be like reading the answer key during an exam. So every score above the diagonal is set to $$-\infty$$. This is the **causal mask**, the black staircase in the figures:

|           | The | class | was | about |
| --------- | --- | ----- | --- | ----- |
| **The**   | ✓   | ✗     | ✗   | ✗     |
| **class** | ✓   | ✓     | ✗   | ✗     |
| **was**   | ✓   | ✓     | ✓   | ✗     |
| **about** | ✓   | ✓     | ✓   | ✓     |

Each word can only listen to itself and the words before it. Poor _The_ has nobody to listen to except itself.

### Softmax: turning scores into a listening budget

**Softmax** is applied to each row. The result, **A**, is an $$N \times N$$ matrix of non-negative weights in which every row sums to 1. You can think of each word as having 100% of its attention to spend, split across the words it is allowed to see. Masked positions get exactly 0, because $$e^{-\infty} = 0$$.

**Why divide by $$\sqrt{d_k}$$?** Dot products tend to grow as $$d_k$$ grows. Very large scores make softmax put almost all of the budget on a single word, like a meeting where everyone only listens to the loudest person. That also makes the gradients tiny and training slow. Dividing by $$\sqrt{d_k}$$ keeps the scores in a comfortable range.

> **Shape tracker:** Q and K ($$4 \times 3$$) $$\rightarrow$$ A is $$4 \times 4$$.

## Step 4. Sharing notes: A · V

_The brown matrix._

$$
\text{head output} = A\, V \qquad (N \times N)(N \times d_v) = N \times d_v
$$

This is the moment tokens actually exchange information. Each output row is a weighted average of the notebook (value) rows, using that word's listening budget as the weights.

Here is a tiny example with two tokens and made-up numbers:

```
V                          A
The    [5  2  3]           The    [1.00  0.00]
class  [1  2  1]           class  [0.25  0.75]

A · V
The    [5  2  3  ]
class  [2  2  1.5]
```

_The_ has nobody before it, so its row is unchanged. _class_ spent a quarter of its attention on _The_, so its new vector is now a blend: mostly itself, with a bit of _The_ mixed in. In a real model, this is how _class_ can learn that it is "**the** class", a specific class, rather than any class.

> **Shape tracker:** A ($$4 \times 4$$) times V ($$4 \times 3$$) $$\rightarrow$$ $$4 \times 3$$.

## Step 5. One head versus many heads

![Figure 2: A multi-head attention layer with three heads](/figures/2026-12-17-attention-by-the-shapes/figure2-multi-head.jpg)

_Figure 2: A multi-head attention layer with three heads. Figure from Stanford CS329Z._

Compared with Figure 1, three things are new: the **stacked layers** (one per head), the **wide brown matrix** (the heads joined together), and the **long curved arrow** on the left (the residual connection).

A single head gives only one listening pattern. But language has many kinds of relationships at once: grammar (which noun goes with which verb), meaning (which words are about the same topic) and position (what came just before me). Imagine handing the same sentence to three readers, each with a different coloured highlighter. Each reader marks different connections.

That is **multi-head attention**: $$h$$ heads run in parallel on the same input. Each head has its own $$W_Q$$, $$W_K$$ and $$W_V$$, so each one can learn its own way of listening.

The $$h$$ outputs are then placed side by side (concatenated):

$$
[\text{head}_1 \mid \text{head}_2 \mid \text{head}_3] \qquad N \times (h \cdot d_v)
$$

In Figure 2, three $$4 \times 3$$ matrices become one **$$4 \times 9$$** matrix. Count the nine columns in the wide brown box.

> **Shape tracker:** three $$4 \times 3$$ heads $$\rightarrow$$ $$4 \times 9$$.

## Step 6. W_O: the editor who merges the notes

$$
O = \text{Concat}\, W_O + b_O \qquad (N \times h d_v)(h d_v \times d) = N \times d
$$

_The pink block and pink matrix at the top. In the figures the data turns a corner here: up into the W_O block, then left to the pink output._

If the heads are three readers, $$W_O$$ is the editor who collects their highlighted notes and writes one clean summary. It has two jobs:

1. **Restore the size** to $$d$$, so the result can be added back to the input.
2. **Mix the heads.** Concatenation only puts the notes next to each other. $$W_O$$ lets them talk to each other and combine.

With a single head, as in Figure 1, $$W_O$$ is $$d_v \times d$$. With three heads, as in Figure 2, it is $$9 \times d$$.

> **Shape tracker:** $$4 \times 9$$ $$\rightarrow$$ O is $$4 \times d$$, back to where we started.

## Step 7. The residual connection: notes in the margin

$$
\text{output} = X + O \qquad (N \times d) + (N \times d) = N \times d
$$

_The curved arrow and ⊕ in Figure 2. Figure 1 leaves this step out._

The original X (before Layer Norm) is added back. A nice way to picture it: the attention layer does not rewrite the page, it **writes notes in the margin**. Each token keeps what it already knew and adds what it learned from the meeting. This also gives gradients an easy path through very deep networks.

Because the output has exactly the same shape as the input, these blocks can be stacked again and again. In a full Transformer block, a feed-forward network comes next.

> **Shape tracker:** $$4 \times d$$ in, $$4 \times d$$ out.

## The whole journey on one line

$$
\underbrace{X}_{N \times d}
\;\rightarrow\;
\underbrace{Q, K, V}_{N \times d_k}
\;\rightarrow\;
\underbrace{A}_{N \times N}
\;\rightarrow\;
\underbrace{A V}_{N \times d_v}
\;\rightarrow\;
\underbrace{\text{Concat}}_{N \times h d_v}
\;\rightarrow\;
\underbrace{O}_{N \times d}
\;\rightarrow\;
\underbrace{X + O}_{N \times d}
$$

## Cheat sheet

| Matrix      | Kind    | Per head | All heads together  |
| ----------- | ------- | -------- | ------------------- |
| X           | data    |          | N × d               |
| W_Q, W_K    | weights | d × d_k  | d × (h·d_k)         |
| W_V         | weights | d × d_v  | d × (h·d_v)         |
| Q, K        | data    | N × d_k  | N × (h·d_k)         |
| V           | data    | N × d_v  | N × (h·d_v)         |
| A           | data    | N × N    | h matrices of N × N |
| head output | data    | N × d_v  | N × (h·d_v)         |
| W_O         | weights |          | (h·d_v) × d         |
| O           | data    |          | N × d               |

## A real example: GPT-2 small

The usual choice is $$d_k = d_v = d / h$$. GPT-2 small has $$d = 768$$ and $$h = 12$$, so each head works with 64 dimensions.

| Matrix                    | Shape     |
| ------------------------- | --------- |
| W_Q, W_K, W_V (per head)  | 768 × 64  |
| W_Q, W_K, W_V (all heads) | 768 × 768 |
| W_O                       | 768 × 768 |

Each attention layer therefore has $$4 \times (768 \times 768 + 768) = 2{,}362{,}368$$ parameters (four weight matrices plus their biases).

Here is a surprise: with $$d_k = d / h$$, **adding more heads does not add parameters**. Twelve heads of size 64 use exactly the same budget as one head of size 768. More heads just cut the same space into more, smaller views, like swapping one wide-angle camera for twelve zoom lenses.

## Takeaways

- Q, K and V are three different projections of the same input: the question, the name tag and the notebook.
- $$Q K^\top$$ decides **who listens to whom**.
- $$A V$$ moves the **information**.
- Multiple heads give several views at once.
- $$W_O$$ merges the views and brings the size back to $$d$$, and the residual adds them to the input as margin notes.
- When in doubt, track the shapes: the inner sizes match and disappear.

## Further reading

- [Stanford CS329Z](https://cs329z.stanford.edu/), the course both attention figures in this post come from.
- Vaswani et al., [Attention Is All You Need](https://arxiv.org/abs/1706.03762) (2017), the original Transformer paper.
- Jay Alammar, [The Illustrated Transformer](https://jalammar.github.io/illustrated-transformer/), a classic visual walkthrough.
- On this blog: [From Perceptron to Deep Learning]({% post_url 2018-01-16-From-Perceptron-to-Deep-Learning %}) for the neural network basics, and [Diffusion LLMs]({% post_url 2026-07-20-diffusion-llms %}) for a different way to generate text with Transformers.
