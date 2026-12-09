# AI Reflection (Phase II)

AI pair members:
- Arina Tsvetkova – 12527615
- Mohamed Moustafa Ebrahem – 12543580

For the 2nd phase of the project, our generative AI usage was mostly about ideas' implementation in code and some consulting on visualization aspects we were not sure of.

In the Phase II we were supposed to "open the blackbox" for the model and look into learnt details. Initially we expected to explore features similar to hidden neurons or saliency maps. But we have met a problem: the Celltypist model was, in fact, a logistic regression. We chose the model out of interest, but we were not aware of some certain model choice guidelines we had to consider. Gladly, we were allowed by the course instructor to leave our model. <br>
The only feature that was truly meaningful for the Phase's context was the matrix of weights for each gene per every model class. The presentation from UE classes was quite helpful to come up with some cells' learnt features, but we could not make any neuron representations (because there were no neurons in the Celltypist model's structure) or saliency maps (because there were no features that could be easily represented in pictures).

Our teammates from the other pair suggested to implement an MLP to have something to represent in Phase II and to have some comparison. While they were working on the MLP implementation, we decided to keep working with CellTypist and to focus on visuals inspired by examples from UE sessions.

We considered how the atlas labels were distributed within each CellTypist class and how to represent correlations between cells. We also felt that we need to think about gene contributions and decision-score differences. 

Our pair is not that confident in programming skills, but one of us is a biologist. Hence, the main challenge was the code implementation rather than brainstorming. However, we still needed some hints or helpful insights on reading plots related to contributing genes. <br>
AI helped us draft plotting code, organize labels into readable biological groups, and reason through what the axes and values represented. It was also useful when we wanted to investigate particular ambiguous cases, and needed to connect the predictions to model scores and gene-level coefficients.

Despite AI being a good tool, we still needed to check the code closer and more careful. Some suggestions assumed columns or variables that were not present in our notebook (and sometimes these assumptions remained even after giving context to the AI agent). Some plots mixed up atlas labels, CellTypist labels, and labels used only for display. We had to trace each quantity to its source, compare new code with the existing baseline notebook, and adjust the plot until its ordering and annotations matched what we intended. We also rejected visual suggestions that made the results harder for us to read. 

For our MLP teammates, they used AI mostly to train MLP and refine the code that draws confusion matrices. Our biologist helped them with brainstorming some of the plotting ideas, but the code was mostly performed by themselves. 

_Small reply on the Midpoint feedback_: we refactored our human-generated code and asked the other, AI pair, to remove some excessive plots. <br>
_Another comment_: to keep the project and presentation not too excessive, we discarded any tasks on exploring age groups difference or studying masking of underexpressed genes and focused purely on two models. 