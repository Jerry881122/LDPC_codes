#include<stdlib.h>
#include<stdio.h>
#include<math.h>
#include <malloc.h>
#include <time.h>

#define RANDMAX 32767
#define length 16*21
#define code_length 32*21
#define iteration_max 20
#define scale_factor 0.75
#define SNR_start 0.6
#define SNR_space 0.2
#define SNR_num 11
#define Ferror_max 10

int funct(int a,int b)
{
	if((a-b)<0)
		return a-b+21;
	else
		return (a-b)%21;
}

float rand49()  // AWGN noise settingfloat rand49(void)  // uniformly distributed in [0,1) /*RANDMAX=7FFF (32767)*/
{
	static int Num=0;
    double number;
    int i;
    i=rand()%(RANDMAX+1);
    number=(double)i/((unsigned)(RANDMAX+1));
    Num++;
    if (Num >=RANDMAX){
		//time_t t;
		//t=time(NULL);
		//srand((unsigned)(t%RAND_MAX));
        Num=0;
    }
    return (float)number;
	// return ((double)rand() + 1.0)/((double)RAND_MAX + 2.0);
}

double Normal(void) // generate standard normal dist. N(0,1) by Polar form of Box-Muller method
{
	static int iset=0;
    static double qset;
    double vx,vy,r,temp;
    if (iset==0)
    {
	    do
        {
		    vx=2.0*rand49()-1.0; // uniformly distributed in [-1,1]
            vy=2.0*rand49()-1.0; // uniformly distributed in [-1,1]
            r=vx*vx+vy*vy;
        } while (r>=1.0 || r==0);
        temp=sqrt(-2.0*log(r)/r);
        qset=vy*temp;
        iset=1;
        return (vx*temp);
    }
    else
    {
   	    iset=0;
        return qset;
    }
}


int main()
{ 
	int i,j,n,m,k,tmp,t,s;
	int massage[length];
	static double matrix[length][code_length];
	static int h[length][code_length];		//�x�sH matrix 
	static int h_g[length][code_length];	//H matrix with �k��identity 
	static int G[length][code_length];		//Generator matrix
	int codeword[code_length]={0};			//codeword					
	double tx[code_length];					
	double llr[code_length];
	double min;
	double parity=1;	//sign for row process
	double code_k,code_n;
	code_k=length;
	code_n=code_length;
	double coderate=code_k/code_n;		//�]�wcoderate 
	int SNR_set;
	int error,Ferror;
	double SNR;
	double var,sigma;
	double frame;
	int massage_out[code_length];
	int decoder_stop;
	int error_tmp;
	int iteration_stop;
	double BER,FER;

	//load base matrix
	int base[16][32];	//base matrix
	int a;	//Ū����ƥ� 
	FILE *fpr;
    fpr=fopen("H_1_2.txt","r");
    for(i=0;i<16;i++)
	{
		for(j=0;j<32;j++)
    	{
			fscanf(fpr,"%d",&a);
    		base[i][j]=a;
    	}
    }
  	fclose(fpr);
  	
  	//base matirx to h matrix
  	for(i=0;i<16;i++)
 	{
 		for(j=0;j<32;j++)
 		{
 			if(base[i][j]==-1)			//��0 
 				for(m=i*21;m<(i+1)*21;m++)
 					for(n=j*21;n<(j+1)*21;n++)
 						h[m][n]=0;
			 else						//��L��identity�k�� 
			 	for(m=i*21;m<(i+1)*21;m++)
 					for(n=j*21;n<(j+1)*21;n++)
 					{
 						if(m%21==funct(n,base[i][j]))		//�base�ȡA���V�k�첾�X��bits 
 							h[m][n]=1;
 						else
 							h[m][n]=0;
					}
		}
	}
	
	//h matrix with right identity (��ⳡ���B�z) 
	int id[length][length];		//h�k�b�� (identity)
	int A[length][length];		//h���b�� 
	for(i=0;i<length;i++)
	{		 
		for(j=0;j<length;j++)
		{
			A[i][j]=h[i][j];
			id[i][j]=h[i][j+length];
		}
	}
	for(i=0;i<length;i++)	//row�W��U 
	{
		if(id[i][i]==0)	//identity�x�}������0,���L�D�srow�洫 
			for(j=i+1;j<length;j++)
				if(id[j][i]!=0)
				{
					for(k=0;k<length;k++)	//swap(id[i][x],id[j][x])
					{
						tmp=id[i][k];
						id[i][k]=id[j][k];
						id[j][k]=tmp;
						
						tmp=A[i][k];		//�ۦP�B�J�索�b���� 
						A[i][k]=A[j][k];
						A[j][k]=tmp;
					}
					break;	//i,j row�洫���� 
				}
				
		if(id[i][i]==0)	//��column���O0�A���L 
			continue;
	
		t=id[i][i];    // ��identity�������A�зǤ� 
        for(k=0;k<length;k++)
        {
        	id[i][k]=id[i][k]/t;
        	A[i][k]=A[i][k]/t;		//�ۦP�B�J�索�b����
        }
			
		for(s=0;s<length;s++)	//�N��column�d�Uidentity��1�A��L��h 
			if(i!=s&&id[s][i]!=0)
			{
				//t=id[s][i];
				for(k=0;k<length;k++)
				{
					id[s][k]=(id[s][k]+id[i][k])%2;
					A[s][k]=(A[s][k]+A[i][k])%2;		//�ۦP�B�J�索�b����
				}
			}
	}
	for(i=0;i<length;i++)	//�X�֦^�@��matrix 
		for(j=0;j<length;j++)
		{
			h_g[i][j]=A[i][j];
			h_g[i][j+length]=id[i][j];
		}
	
	
	//H matrix to G matrix
	for(i=0;i<length;i++)
	{
		for(j=0;j<length;j++)	//G matrix���b��identity 
			if(i==j)
				G[i][j]=1;
			else
				G[i][j]=0;
		for(j=0;j<length;j++)
		{
			G[i][j+length]=h_g[j][i];
		}
	} 
	

	//���դ��P��SNR���G 
	for(SNR_set=0;SNR_set<SNR_num;SNR_set++)
	{
		SNR=SNR_start+SNR_set*SNR_space;	//�]�wSNR
		error=0;	//�`�@����bits
		frame=0;	//�@�ǴX��codeword
		Ferror=0;	//�@���X��codeword 
		
		//AWGN noise setting
		var = 1.0/(2.0*coderate*pow(10.0,SNR/10.0));
		sigma=sqrt(var);  // AWGN noise setting
		
		do
		{
			decoder_stop=1;
			//reset codeword
			for(j=0;j<code_length;j++)		
				codeword[j]=0;
			//random message
			for(i=0;i<length;i++)
                massage[i] = rand()%2;// rand()%2;	
			//generate codeword
			for(i=0;i<length;i++)
				if(massage[i]==1)
					for(j=0;j<code_length;j++)
						codeword[j]=(codeword[j]+G[i][j])%2;
			//modulation(BPSK)+noise
			for(i=0;i<code_length;i++) 
		        llr[i]=1-2*codeword[i]+sigma*Normal();
			//log-likelihood-ratio
			//for(i=0;i<code_length;i++)
			//	llr[i]=2*tx[i]/var;
		    
			//initialization	
			for(i=0;i<length;i++)
				for(j=0;j<code_length;j++)
					if(h[i][j]==1)
						matrix[i][j]=llr[j];
					else
						matrix[i][j]=0;
			
			iteration_stop=0;
			//iteration			
			for(i=0;i<iteration_max;i++)
			{
				//row operation (bit to vector)
				for(j=0;j<length;j++)
				{
					parity=1;
					double minsum[code_length]={0};
					for(m=0;m<code_length;m++)
					{
						min=0;
						if(h[j][m]==1)	//node���s�u�~�n�B�z  �Yh[][]=1 
						{
							parity=parity*matrix[j][m];		//parity for sign
							min=50;
							for(n=0;n<code_length;n++)	//min-sum algorithm
							{
								if(n!=m&&h[j][n]==1)	//�ư��ۤv���̤p�� 
								{
									if(min>fabs(matrix[j][n]))
										min=fabs(matrix[j][n]);
								}
							}
						}//����matrix[j][m]��min-sum					
						minsum[m]=min;		
					}//����row j ��min-sum
					for(m=0;m<code_length;m++)	//�N��row ��min-sum���� 
					{
						if(h[j][m]==1)	
							if(matrix[j][m]*parity>0)
								matrix[j][m]=minsum[m]*scale_factor;
							else	//parity<0
								matrix[j][m]=-minsum[m]*scale_factor;
					} 
				}	
				
				//column operation
				double sum[code_length]={0};
				//calculate sum array
				for(j=0;j<code_length;j++)
				{
					sum[j]=sum[j]+llr[j];
					for(m=0;m<length;m++)
						sum[j]=sum[j]+matrix[m][j];
				}
				//upload matrix
				for(j=0;j<length;j++)
					for(m=0;m<code_length;m++)
						if(matrix[j][m]!=0)
							matrix[j][m]=sum[m]-matrix[j][m];
											
				
				//determine the result of decoded massage
				for(j=0;j<code_length;j++)
				{
					if(sum[j]<0)
						massage_out[j]=1;
					else
						massage_out[j]=0;
				}
				error_tmp=0;
				for(j=0;j<length;j++)
				{
					if(massage[j]!=massage_out[j])
						error_tmp=error_tmp+1;
				}
				int end[length]={0};
				int end_flag=1;
				//��������:Hx�O�_����0 
				for(j=0;j<length;j++)
				{
					for(m=0;m<code_length;m++)
						if(h[j][m]==1)
							end[j]=(end[j]+massage_out[m])%2;
				}
				int end_sum=0;
				for(j=0;j<length;j++)
				{
					end_sum=end_sum+end[j];
				}
				if(end_sum!=0)	//Hx�D0 
					end_flag=1;
				else
					end_flag=0;		//��Hx����0 flag=0 (codeword����Hx=0������) 
					
				if(end_flag==0)	//�F����������A���Aiteration 
					break;	//���Xiteration��for 
			}//end decoder iteration
			//printf("frame=%f error=%d\n",frame,error_tmp);

			if(error_tmp>0)	//iteration��codeword�٬O������Ferror++ 
				Ferror=Ferror+1;
			error=error+error_tmp;
			frame++;			//�h���դF�@��codeword 
				
			if(Ferror==Ferror_max)
				decoder_stop=0;
		}while(decoder_stop==1);
		
		BER=error/(frame*length);
		FER=Ferror/frame;
		printf("SNR=%f BER=%.2E FER=%.2E error=%d frame=%f\n",SNR,BER,FER,error,frame);
	}//end SNR loop
	return 0;	
} 
