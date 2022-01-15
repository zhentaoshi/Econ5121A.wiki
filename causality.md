
### Statistical level

This is a statistical interpretation
The regression model
$$
y_i = \alpha D_i + x_i\beta + e_i
$$
is a passive world. Individual is uncertain, but the aggregation is certain:
$$
E[y|D, x] = \alpha D + x\beta
$$



Man can only observe, but cannot manipulate.
When $(D \perp  e )| x$, it is sufficient to interpret as causality.

Worldly scene can be found for this model of passive observation.


### Potential outcome

Potential outcome is a philosophical world. Parallel worlds.
$$
\begin{align}
y_{i1} & = \alpha_i + x_i\beta + e_i \\
y_{i0} & = \phantom{\alpha + } x_i \beta + e_i
\end{align}
$$
Notice that $e_i$ are the same in $(y_{i1},y_{i0})$, so that
$$
\alpha_i = y_{i1}-y_{i0}
$$
is the individual treatment effect.
We are playing with a thought experiment to be able to manipulate.
This is, we can keep everything else the same but manipulate something.

There is no world scenario for it, because one and only one $(Y(1), Y(0))$ can be
observed.

For an individual, there is not way to identy the
$$
ATE_x = E[\alpha_i | x ] = E[y_{i1}-y_{i0} | x ]
$$

If we assume unconfoundedness $( (y_{i1}-y_{i0})\perp D) | x$, we can continue the above equation to have
$$
E[y_{i1}-y_{i0} | x ]  =  E[y_{i1}-y_{i0} | D_i,  x ]  
$$

We derive some implication from the infeasible model.
This implication can find a counterpart in the statistical world.



### Connection



When $(D \perp  e )| x$, it is sufficient to interpret as causality.
