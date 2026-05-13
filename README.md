### *Hey, can we estimate the importance of a webpage in the network?*  
<br>

<img src="https://upload.wikimedia.org/wikipedia/commons/thumb/5/55/Page_rank_animation.gif/960px-Page_rank_animation.gif?utm_source=commons.wikimedia.org&utm_campaign=index&utm_content=thumbnail&_=20250414161624"
     alt="An animation of the PageRank algorithm running on a small network of pages"
     height="288">
<figcaption>
    Image credit: Wikimedia Commons
</figcaption>  


# Scope
This project contains the files for the academic project for the course *Computational Linear Algebra for Large Scale problems* focused on **Eigenvalue and Eigenvector decomposition of large matrices**.  

The aim of the present project is to understand how it is possible to solve the ranking
problem, i.e. the problem of ranking a large number of elements, using tools from numerical
linear algebra among which numerical approximation of **eigenvalues** and **eigenvectors**.
In particular, the focus will be on the ranking problem related to Google’s search engine. The
algorithm that lies at the basis of this well known web search engine is the Google’s
**PageRank** algorithm.

Mathematical topics involved: *graph theory*, *Perron-Frobenius theorem* and *Markov chain theory*.

The [eigendecomposition_pagerank](eigendecomposition_pagerank.pdf) pdf file contains a report with mathematical explanation and implementation details.

# Language
The code is developed entirely in Matlab 2023. The code may be suboptimal, since it was an opportunity to experiment with Matlab (despite not being my best known coding language).

# Dataset
The code reads data from *edges_file_matlab.txt*, that contains the adjacency matrix of a simulated small world network.

# Instruction
- Run *HW_eigenvalues.m* in MATLAB.

**Output**: CSV file containing the table provided in step 19 from the report will be produced.

# Author
Corrado Navilli
