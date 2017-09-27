## **Note** this workflow is a work-in-progress and is still being altered. It is currently being tested and so should be used cautiously.

One drawback of using PICRUSt is that it restricts users to picking against OTUs in the [Greengenes database](http://greengenes.lbl.gov/Download/). This is not ideal for several reasons including that a large proportion of OTUs are typically _de novo_ and OTU picking is gradually being replaced by error correction approaches like [DADA2](http://benjjneb.github.io/dada2/) and [deblur](https://github.com/biocore/deblur).

To get around this drawback the user can run the genome prediction steps of PICRUSt themselves (rather than having a pre-calculated supplied for reference OTUs). 
