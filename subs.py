import a_hamming as A

class SubstitutionMatrix:
    def __init__(self,filename):
        self.filename=filename
        matrix={}
        self.matrix=matrix
        index=0
        mr1=open(filename,"r")
        lines=mr1.readlines()
        bases=lines[0].strip().split("  ")
        #print(bases)
        #we get the first set of bases

        for i in range(1,len(lines),1):# this is the row iteration
            row=(lines[i].strip().split())
            
            for i in range(0,4,1):
                key=row[0]+bases[i]
                matrix[key]=row[i+1]
              #  print("THE Key is",key,"the value is ",row[i+1])
           # print("\n")
    def __getitem__(self, key):
        a,b=key
        k=a+b
        if not k in self.matrix:
            raise KeyError(f"key {key} not in the Subs Matrix")
        return self.matrix[k]
class AlnSeq(A.AlnSeq):
    def __init__(self, str1, str2, subs_matrix):
        super().__init__(str1, str2)
        self.matrix = subs_matrix
    def compute_hamming_similarity(self):
        score=0
        str1=self.str1
        str2=self.str2
        for i in range(len(str1)):
            key=str1[i]+str2[i]
            #print(key)
            print(float(self.matrix[key]))
            score+=float(self.matrix[key])
        return score      
  
if __name__ == "__main__":
    sm = SubstitutionMatrix("TTM.txt")
    #print("printing the score of two nucleotides:",sm["T","T"])
    old_alnseq = A.AlnSeq("ATC","AGC")
    print("printing str1:",old_alnseq.str1)
    new_alnseq = AlnSeq("ATC","AGC",sm)
    print("printing str1",new_alnseq.str1)
    print("printing the score of similarity", new_alnseq.compute_hamming_similarity())
    
    