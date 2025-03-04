Herein are the analyses performed on the genomic data collected within the FITNESS project. 

The approach we will take is to first sequence every founder fish that was stocked into every lake, i.e. about 10,000 fish. These will be genotyped using a DeepVariant model trained specifically for threespine stickleback. After genotyping all of the founder fish we will then design a SNP chip with markers that we identify as useful for tracking. This will allow us to genotype hundreds of fish from each lake in each generation after the introduction. From there we 'simply' need to trace allele frequencies and match them to changes in phenotypes. . . . easy! 

# 2.1. Training DeepVariant for Stickleback genomes

In this project we will be calling variants in ~10,000 fish, with the aim of identifying about 50k to track through multiple generations. This means we care a lot about precision, i.e. we do not want to waste space on our SNP chip with SNPs that aren't real. To ensure maximum accuracy of SNP calling we therefore decided to use DeepVariant over GATK4, as it has been shown to be more precise in its calls. 

However, DeepVariant (henceforth DV) has been trained using Human data. And while it performs great in this species, it can have issues in others. [Here is a nice blog post](https://google.github.io/deepvariant/posts/2018-12-05-improved-non-human-variant-calling-using-species-specific-deepvariant-models/) from the DV devs showing how the human-trained model has trouble calling SNPs in some regions in mosquitos. The reason they found for this was that SNP density in humans is much lower than in mosquitos, and so when multiple true SNPs are found close to each other, the human-trained model decided these were not true SNPs. Human's notoriously have low SNP density compared to other vertebrates, so this is likely a problem that will arise if we tried to use the human-trained DV model an other species too. However this is only one example of a species specific characteristic that could impact the accuracy of DV. For this reason, we decided to retrain DV specifically for threespine Stickleback. This process is documented below.

## 2.2. Making the training data

To train a DV model we must have data across loci for which we are confident of the genotype. We can give such data to the DV training algorithm, along with the true "label" (i.e. genotype) so the model can learn what true calls look like. Of course, for humans, dozens of labs and thousands of people have worked hard for decades to validate SNP calls, meaning that the training dataset for humans contains millions of high confidence genotype calls that can be used for DV training. In threespine stickleback, and other non-model organisms, such training datasets don't exist. So we have to make one. 

In this situation, one good way to create training data is by sequencing "trios", i.e. mother, father and offspring of a single cross. We can then be sure of the genotypes at many loci by making sure that they match Mendelian segregation expectations among the parents and offspring. For instance, at a position with the reference allele (REF) A and alternative allele (ALT) T, if the mother's genotype is AA (HOM_REF) and the father's genotype is TT (HOM_ALT) then the offspring genotype should be AT (HET). 

Using these expectations, we can find loci in the offspring that we are confident are HOM_REF, HOM_ALT and HET. The HOM_REF sites can be given to DV to show what "true negative" variant calls can look like. Whereas the HOM_ALT and HET sites can be used to teach DV what "true positive" variant calls look like. 

We therefore sequenced 5 trios (i.e. 15 samples). Raw data was quality filtered, trimmed, and aligned to the latest threespine reference genome, and quality filtered alignments were then used for initial SNP calling with GATK4. We then used a series of locus filters to create the two categories of training data - "Confident regions" (all regions in which we are confident of the calls) and "Truth variants" (all variant positions that we are confident in). Note that all Truth variants are also in the Confident regions list. The code to do this can be found [here](https://github.com/DanJeffries/FITNESS/blob/master/code/DV_training/10_make_training_data.sh). The general approach is quite simple - check the genotypes of the parents, and using various filters (e.g. Depth, genotype quality, allele depth, etc), retain loci in which both parents have confident calls. I then checked the offspring genotype to make sure it matched mendelian expectations, however I put no filters on the evidence offspring calls (e.g. depth, genotype quality, allele depth). The reasoning being that we want the training data to contain loci for which we know the right answer, but where the data is not great, as this is likely to occur a lot in the real world. 

However, this process of creating training data proved tricky. The issue is that there is a push and pull between including loci in the training data for which we are confident of the label (genotype), and keeping the training dataset "representative" of real world data. This concept of "representativeness" is a key one in Deep Learning. In my first rounds of training, the filtering I used to create the training dataset was too conservative - I prioritised confidence, but in doing so I inadvertently produced a training dataset that was too "clean". For instance, at first I required a confident heterozygous locus in the offspring to have one parent with each of HOM_REF and HOM_ALT calls with at least 15x depth, and no alleles supporting the other allele. This meant that I was very confident in the offspring call. However, loci which sequence and align cleanly in the parents are likely to do so in the offspring too, due to the intrinsic nature of a given locus (e.g. good sequencing accessibility to the region, no significant allele sequencing bias, repetitiveness). I realised therefore that I needed to sacrifice some confidence in order to make a more "messy" training dataset which was more "representative" of real world data. 

Long story short this worked. I relaxed the filters for the parent genotypes, allowing lower depths, and more reads supporting the uncalled alleles. I also disregarded the GATK genotype calls and only used allele depths to make decisions on what the parent genotypes were. This is because GATK is tuned to be over sensitive to variant calls. This new training dataset resulted in much better performance in the trained models, exceeding that of the human-trained model when tested in stickleback. 

However, **If i was to do this again** I would slightly change the way we collected our training data. Specifically I would sequence, if available, more than one offspring from each cross. Each additional offspring from the same cross would give another independent check of the mendelian expectations for a given locus. This would mean that we could further relax filters for the training data, while maintaining good confidence. I think this would result in even better models. 

## 2.3. Training the model
Once the training data was made, there were several important hyperparameters to assess before settling on the ones to use for the final model training. Specifically the two most important were "batch size" and "learning rate". Batch size refers to the number of examples (loci) considered by each iteration of the training cycle, and "learning rate" is essentially how big an adjustment to the parameters of the network are made every iteration. If either of these things are tuned wrong, then the model either learns too slowly, or overshoots the optimum. I performed a rudimentary "gridsearch" of these parameters, one at a time. First testing how different batch sizes, affect learning, and then the learning rate. 

Each training parameter test involved training a model and then testing the performance of that model. Each test training run was initiated using the human_wgs model and was run for 2 epochs of 500k examples. I deemed a training run to be an adequate test of a parameter if the training run converged (i.e. accuracy plateaued after some period of training). To check that training converged, I used the "F1_weighted" score, which gives overall accuracy of the model at every iteration. See example training curve below (this one is for the winner of the learning rate tests):

![example training plot](https://github.com/DanJeffries/FITNESS/blob/master/plots/training_plots/example_training_curve.png)

Once training was complete for each test parameter, the performance of the resulting models was compared to the GATK calls and the human_wgs model by calling variants with each model and assessing their accuracy using [Hap.py](https://github.com/Illumina/hap.py/blob/master/doc/happy.md). 

The results can be seen below, I only give a few of the most useful accuracy metrics from Hap.py (***Note***, the F1 scores below are not the same as those output during training in the plot above).

GATK and the human_wgs DV model accuracies are here for reference, but note that, as the gridsearch test models were only trained for 2 epochs with a small subset of all examples, comparisons are only useful between test models for the same test parameter. Comparison with the GATK and human baseline models will be done after the final model training below. 

| SNP caller      |Recall (INDEL/SNP)|Precision (INDEL/SNP)|F1 (INDEL/SNP)| 
| :---            |    :----:        |    :----:           |    ---:      |
| GATK4 (filtered)\*| 0.38 / 0.524     |  0.956 / 0.99       | 0.539 / 0.685|
| human_wgs       | 0.935 / 0.993    |  0.92 / 0.968       | 0.927 / 0.98 |

\* Unfiltered GATK4 calls were highly inaccurate (many false positives as expected) and not useful for baseline comparison. We thus compare to the filtered callset that we would usually produce when SNP calling for such an application. Filters used for the GATK4 callset were as follows:
```
bcftools filter -i 'INFO/QD >= 2.0 & INFO/FS <= 60 & INFO/SOR <= 3.0 & INFO/MQ >= 40.0 & INFO/MQRankSum >= -12.5 & INFO/ReadPosRankSum >= -8.0' 
bcftools filter -i 'QUAL >= 30'       
bcftools filter -i 'FORMAT/DP >= 20'  
bcftools filter -i 'FORMAT/DP <= 100' 
bcftools filter -i 'FORMAT/GQ >= 30'
```

### 2.3.1. Batch size tests

| *Batch Size*    | Learning rate | N_examples    | Downsampling  |Recall (INDEL/SNP)|Precision (INDEL/SNP)|F1 (INDEL/SNP)  |   Result  |
| :---            |    :----:     |    :----:     |    :----:     |    :----:        |    :----:           |    :----:      |  :----:   | 
| 32              | 0.01          | ~500k         | None          | 0.91  / 0.986    | 0.922 / 0. 967      | 0.916 / 0. 976 |  WINNER!  |
| 64              | 0.01          | ~500k         | None          | 0.900 / 0.983    | 0.911 / 0.963       | 0.91  / 0.973  |           |
| 128             | 0.01          | ~500k         | None          | 0.868 / 0.975    | 0.893 / 0.959       | 0.881 / 0.967  |           |
| 256             | 0.01          | ~500k         | None          | 0.88  / 0.978    | 0.896 / 0.957       | 0.889 / 0.968  |           |
| 512             | 0.01          | ~500k         | None          | 0.817 / 0.958    | 0.840 / 0.935       | 0.828 / 0.946  |           |
| 1024            | 0.01          | ~500k         | None          | 0.842 / 0.933    | 0.682 / 0.807       | 0.754 / 0.865  |           |

### 2.3.2. Learning rate tests

| Batch Size      | *Learning rate*| N_examples    | Downsampling |Recall (INDEL/SNP)|Precision (INDEL/SNP)|F1 (INDEL/SNP) |   Result  |
| :---            |    :----:      |    :----:     |    :----:    |    :----:        |    :----:           |    :----:     |  :----:   | 
| 32              | 0.1            | ~500k         | None         | 0.889 / 0.982    | 0.918 / 0.966       | 0.904 / 0.974 |           |
| 32              | 0.01           | ~500k         | None         | 0.878 / 0.979    | 0.925 / 0.972       | 0.901 / 0.975 |           |
| 32              | 0.001          | ~500k         | None         | 0.868 / 0.975    | 0.922 / 0.976       | 0.894 / 0.975 |           |
| 32              | 0.0001         | ~500k         | None         | 0.912 / 0.985    | 0.921 / 0.968       | 0.917 / 0.976 |  WINNER!  |
| 32              | 0.00001        | ~500k         | None         | 0.880 / 0.976    | 0.907 / 0.958       | 0.894 / 0.967 |           |

### 2.3.3. Learning rate decay rate tests

| Batch Size      | *Learning rate* | N_examples    | Downsampling | LR decay rate | Recall (INDEL/SNP)|Precision (INDEL/SNP)|F1 (INDEL/SNP) |   Result  |
| :---            |    :----:      |    :----:     |    :----:    |     :----:    |   :----:        |    :----:           |    :----:     |  :----:   | 
| 32              | 0.0001         | ~500k         | None         |     0.9       |  0. / 0.    | 0. / 0.       | 0. / 0. |           |
| 32              | 0.0001         | ~500k         | None         |     0.925     |  0. / 0.    | 0. / 0.       | 0. / 0. |           |
| 32              | 0.0001         | ~500k         | None         |     0.95      |  0. / 0.    | 0. / 0.       | 0. / 0. |           |
| 32              | 0.0001         | ~500k         | None         |     0.975     |  0. / 0.    | 0. / 0.       | 0. / 0. |           |
| 32              | 0.0001         | ~500k         | None         |   0.999 (def) | 0.912 / 0.985    | 0.921 / 0.968       | 0.917 / 0.976 |          |

### 2.3.3. Downsampling test

| Batch Size      | *Learning rate* | N_examples    | Downsampling | LR decay rate | Recall (INDEL/SNP)|Precision (INDEL/SNP)|F1 (INDEL/SNP) |   Result  |
| :---            |    :----:      |    :----:     |    :----:    |     :----:    |   :----:        |    :----:           |    :----:     |  :----:   | 
| 32              | 0.0001         | ~500k         | 0.5         |     ???     |  0. / 0.    | 0. / 0.       | 0. / 0. |           |

### 2.3.4. Final model training

Based on the above tests, I will use a BS=32, No downsampling???, LRDR=???. While the learning rate tests suggest 0.0001 is the best, this is somewhat dependent on the assumption that this value is not so small that the model gets stuck in local parameter space. I therefore think it is prudent to use a manual step-down of the LR. I will thus run a first Epoch at LR=0.001, I will then run a second at 0.0001, and a third at 0.00001. I will keep LDR the same for all of these. I will use 1 million examples for this training, which are a shuffled subset of loci from from all chromosomes from 5 offspring. 

As training is a stochastic process, it is worth running several models in parallel with these final training parameters. I will train 5 models concurrently, as this is all the cluster allows me to do. 

#### FINAL TRAINING PARAMS

| Model      | N_examples | Batch size |   Initial learning rate (Ep1/Ep2/Ep3)  | LR decay rate | Downsampling | Recall (INDEL/SNP)|Precision (INDEL/SNP)|F1 (INDEL/SNP) |   Result  |
| :---            |    :----:      |    :----:     |    :----:    |     :----:    |   :----:        |    :----:           |     :----:           |    :----:     |  :----:   | 
| 1              | 1M         | 32            | 0.001/0.0001/0.00001 |     ???     |      ???     | 0. / 0.    | 0. / 0.       | 0. / 0. |           |
| 2              | 1M         | 32            | 0.001/0.0001/0.00001 |     ???     |      ???     | 0. / 0.    | 0. / 0.       | 0. / 0. |           |
| 3              | 1M         | 32            | 0.001/0.0001/0.00001 |     ???     |      ???     | 0. / 0.    | 0. / 0.       | 0. / 0. |           |
| 4              | 1M         | 32            | 0.001/0.0001/0.00001 |     ???     |      ???     | 0. / 0.    | 0. / 0.       | 0. / 0. |           |
| 5              | 1M         | 32            | 0.001/0.0001/0.00001 |     ???     |      ???     | 0. / 0.    | 0. / 0.       | 0. / 0. |           |









