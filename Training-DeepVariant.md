In this project we will be calling variants in ~10,000 fish, with the aim of identifying about 50k to track through multiple generations. This means we care a lot about precision, i.e. we do not want to waste space on our SNP chip with SNPs that aren't real. To ensure maximum accuracy of SNP calling we therefore trained a DeepVariant model specifically for threespine. This process is documented below. . . 

## Training data

To train a model 