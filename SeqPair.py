import subs as s
class SeqPair:
    def __init__(self, str1, str2):
        if (type(str1)!=str):
            raise TypeError("str1 not string")
        if (type(str2)!=str):
            raise TypeError("str2 not string")
        self.str1=str1
        self.str2=str2
    def Traceback(self, matrix, moves):
            aligned1 = ""
            aligned2 = ""

            i = len(self.str1)
            j = len(self.str2)

            while i > 0 or j > 0:

                move = moves[i][j]

                if move == "diagonal":
                    aligned1 = self.str1[i-1] + aligned1
                    aligned2 = self.str2[j-1] + aligned2
                    #print("diagonal:",aligned1,"And",aligned2)
                    i -= 1
                    j -= 1
                elif move == "up":
                    aligned1 = self.str1[i-1] + aligned1
                    aligned2 = "-" + aligned2
                    #print("up",aligned1,"And",aligned2)
                    i -= 1

                elif move == "left":
                    aligned1 = "-" + aligned1
                    aligned2 = self.str2[j-1] + aligned2
                    #print("left: ",aligned1,"And",aligned2)
                    j -= 1

                else:
                    break

            return aligned1, aligned2
   
    def Global_align(self):
        str1=self.str1
        str2=self.str2
        l1=len(str1)
        l2=len(str2)
       # print("the len of the str1",l1,"\nthe len of the second str2",l2)
        matrix=[[0]*(l2+1) for _ in range(l1+1)]
       # Moves matrix (SAME SIZE as matrix)
        moves = [['stop'] * (l2 + 1) for _ in range(l1 + 1)]
        #print("Initializing the matrix")

        gap_penalty=-2
        matching=s.SubstitutionMatrix("TTM.txt")
        #matching["A","T"]
        #gap with gap=0
        #assignment to the first line, first column
        for i in range(0, l1+1,1): #COLUMNS
            matrix[i][0]=gap_penalty*i
            #print(matrix[i][0])
        for j in range(0, l2+1,1):  #ROWS
                matrix[0][j]=gap_penalty*j
                #print(matrix[0][j])
        #calculation is from second line second column
        #up with gap, down with gap, diagonal with match
        #we built the matrix
        for j in range(1,l2+1):
             for i in range(1,l1+1):
                 # print("the nucleotide is %s %s",str1[i-1],str2[j-1])

                  up = matrix[i-1][j]+gap_penalty
                  diagonal = matrix[i-1][j-1]+int(matching[str1[i-1],str2[j-1]])
                  left = matrix[i][j-1]+gap_penalty

                  value=max(left,diagonal,up)
                  matrix[i][j]=max(left,diagonal,up)
                  
                  if (value==diagonal):
                       moves[i][j]=("diagonal")
                       
                  elif (value==up):
                       moves[i][j]=("up")

                       #left we take from the i part with gap
                  elif (value==left):
                       moves[i][j]=("left")

                  #print("the matrix score at %d and %d is %d",str1[i-1],i,"the second nucleotide",str2[j-1], j, matrix[i][j])
       # print("\n Score Matrix:\n")

        #for row in matrix:
         #   for value in row:
          #      print(f"{value:4}", end="")   # 4 spaces width
           # print()

            
       # print("\n Printing the movement matrix:\n")

        #for row in moves:
         #   for value in row:
          #      print(f"{value:4}", end="  ")   # 4 spaces width
           # print()
        return matrix, moves
        # we need to backtrack to identify the best alignment global alignment 
        

              
if __name__=="__main__":
    test=SeqPair("TA", "TCA")
    matrix, moves=test.Global_align()
    print(test.Traceback(matrix, moves))