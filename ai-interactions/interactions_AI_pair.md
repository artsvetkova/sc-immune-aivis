Prompts to the AI:

- we are working right now with our label mismatch, so let's consider it a bit later. right now we want to perform at least 3 UMAPs:
    1) for each age group perform UMAP to look at the clusters of types from datasets
    2) take the same umap, but add labels with model predictions, so we could see what changed
    3) on the same umap mark cells with the wrong type


- is there anything else we need to do here? 
also give us the code for it pls


- Do you have any ideas how we can adjust and match the Labels?


- i noticed that you suggested to make batch check. why did you decide to do it?


- don't you think it's better to make the umaps interactive? why did you decide to make it just straight pictures? 
since we have a lot of cells, the visuals look quite messy. maybe we could make the UMAPs interactive?
-> added phase1_umaps.ipynb


- we are also thinking of playing with gene filtering. let’s say, we want to perform the classification, but with the consideration of only top-50% expressed genes or top-10% or something else. what else would you suggest here to look at different model behaviour?


- I think we would remove the UMAPs with exact match, because we can't match the labels exactly with each other. 
But instead, what would you suggest us to implement to visually compare UMAP with dataset labels and UMAP with model labels? Maybe do something semi-transparent or?

- 5_umaps.ipynb
Based on these notebooks, let’s make something interactive. 
Can you give me UMAPs that can focus on certain clusters of dataset or model?
I think it would also be great to add some feature where we can select the clusters

- umaps_interactive_colab (1).ipynb environment.yml
got error

- Can you add zoom in?


----------- Phase 1 -----------

- Can you give me a code to train an MLP based on the iha_expression_prepared (adata)? there should be some dataset labels and ground truth. Don't use the labeling of the cell typist model classes

- TypeError                                 Traceback (most recent call last)
/tmp/ipykernel_16864/4219151753.py in <cell line: 0>()
     73         random_state=RANDOM_STATE_ATLAS, verbose=True,
     74     )
---> 75     mlp_atlas.fit(X_atlas[idx_train_atlas], y_atlas[idx_train_atlas])
     76     joblib.dump(dict(mlp=mlp_atlas, scaler=scaler_atlas, gene_cols=gene_cols, idx_train=idx_train_atlas,
     77                      idx_test=idx_test_atlas, settings=settings, cell_ids=cell_ids_atlas, y=y_atlas),

6 frames

/usr/local/lib/python3.13/dist-packages/sklearn/neural_network/_multilayer_perceptron.py in _score_with_function(self, X, y, score_function)
    767         y_pred = self._predict(X, check_input=False)
    768 
--> 769         if np.isnan(y_pred).any() or np.isinf(y_pred).any():
    770             return np.nan
    771
TypeError: ufunc 'isnan' not supported for the input types, and the inputs could not be safely coerced to any supported types according to the casting rule ''safe''

- y_test, pred_test = y_atlas[idx_test_atlas], pred_atlas[idx_test_atlas]
labels = label_encoder.inverse_transform(mlp_atlas.classes_)
cm = confusion_matrix(y_test, pred_test, labels = labels)
cm_row = np.divide(cm, cm.sum(axis = 1, keepdims = True),
                   out = np.zeros(cm.shape, dtype=float),
                   where = cm.sum(axis = 1, keepdims = True) > 0)
plt.figure(figsize=(14, 14))
sns.heatmap(pd.DataFrame(cm_row, index=labels, columns=labels), cmap="viridis", linewidths=0)
plt.xlabel("prediction")
plt.ylabel("truth")
plt.title("Confusion Matrix MLP")
plt.tight_layout()
plt.show()
Is the confusion matrix scaling ratio across column or rows?

-umaps interactive.ipynb
Make it runnable on colab (add library install section on top and change directory to "./drive/MyDrive/sc_immune_data")

