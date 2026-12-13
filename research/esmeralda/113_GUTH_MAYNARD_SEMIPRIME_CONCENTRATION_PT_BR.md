# Etapa 113 — Concentração semiprima até 11/13 pela densidade de zeros de Guth–Maynard

13/12/2026. HEAD inicial 725bdd4bbed8cba4dcf4b87d6676ea1fec8efa20 (112), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35,38,58,62,82,84,96,110–112. Em vez de aumentar o crivo superior pontual, quantificamos a parcela semiprima inevitável da etapa 112 em quase todas as janelas, usando o Corolário 1.4 de Guth–Maynard (2026). Não se usa RH, nem os lemas recíprocos assinados 105–108. A redução de F_Q aos semiprimos livres de quadrados usa 112 conforme indicado abaixo. Não é cota em todas as janelas.

## 1. Resultado

H=2n+1, X=n², B=(n+1)², W_n(t)=30v²(1-v)², v=(t-X)/H na janela aberta, zero fora. Defina

    U(n,c)=sum_{X<pq<B, p<q primos, p<=n^c} 2log p W_n(pq),
    U(n)=U(n,1), L(c)=2log(2/(2-c)), c_*=11/13.

A definição coincide com a parte livre de quadrados de F_1 da etapa 112: p<=n automaticamente, A(pq)=2log p. Então

    (1/N) sum_{N<=n<2N} sup_{0<=c<=c_*} |U(n,c)/H-L(c)| -> 0.        (1)

Em particular, a parcela até c_* tende a L(c_*)=2log(26/15)=1.100092673838544 em probabilidade sobre as bases. Da etapa 58 (média macroscópica com kernel), o restante positivo tem média normalizada

    (1/N) sum_{N<=n<2N} (U(n)-U(n,c_*))/H -> 2log(15/13)
                                                  =0.2862016872813465. (2)

Logo para qualquer T>L(c_*),

    limsup (1/N) #{N<=n<2N: U(n)/H>=T}
       <= min(1, 2log(15/13)/(T-L(c_*))).                           (3)

Em T=2, a cota é 0.3180346230785078, contra 0.693147... pela aplicação direta de Markov à média de U da etapa 58. Pelo resultado pontual da etapa 112, (3) vale também para F_{Q_*} e min_{Q<=n^D} F_Q, D>0 fixo, pois ambos diferem de U em o(H) uniformemente. Para F_Q arbitrário não se afirma essa cota superior. Não é uma estimativa de E_Q completo: setores com quatro ou mais fatores de expoente ímpar podem ter ambos os sinais. Não se conclui que U/H converge em probabilidade integralmente, nem que 31.8% seja a frequência real de desvios.

## 2. Transferência discreta de intervalos quase todos para janelas de quadrados

Fixe 0<c<11/13. Escolha delta>0 pequeno e epsilon>0 tais que 1-delta-c > (2/15+epsilon)(2-c). Para p primo<=N^c congele Y=N²/p, h=floor(N^(1-delta)/p); h>=1 e h tende a infinito uniformemente. Nos dois blocos [Y,2Y], [2Y,4Y], Guth–Maynard, Cor.1.4, aplica-se com comprimento INTEIRO h, pois a desigualdade de expoentes acima garante h >= (2Y)^(2/15+epsilon), com folga para o piso, e h<=Y^.99. A razão (1-delta-u)/(2-u) decresce em u=log p/log N, logo o extremo c é o pior. A fonte dá exceção de O(Y exp(-c0(log N)^1/4)) inteiros x e erro O_epsilon(h exp(-c0(log N)^1/4)) na contagem pi(x+h)-pi(x) fora da exceção. Como a contagem é <=h para todo x, segue, com c0>0 absoluto ajustado,

    sum_{Y<=x<=4Y, x inteiro} |pi(x+h)-pi(x)-h/log x|
         <<_c Y h exp(-c0(log N)^1/4).                            (4)

Não aplicamos diretamente o teorema aos pontos esparsos n²/p: o conjunto excepcional de tamanho o(Y) pode conter todos eles.

Para cada n em [N,2N), escreva V_n(x)=W_n(px), S_{p,n}=sum_{q primo} V_n(q). Como p<=N^c, todos os q em seu suporte são >p. A altura de V_n é 15/8, a constante de Lipschitz <=15p/H (inclusive extensão por zero). Exatamente, por Fubini em inteiros,

    sum_x V_n(x)[pi(x+h)-pi(x)] = sum_{q primo} sum_{j=1}^h V_n(q-j).

Só primos q no intervalo [n²/p,(n+1)²/p+h] podem contribuir para a diferença com h S_{p,n}. Há O(H/p+h+1)=O(H/p) inteiros ali, pois h<=H/p e p<N. Cada diferença |V_n(q-j)-V_n(q)|<=15pj/H. Portanto

    S_{p,n} = (1/h)sum_x V_n(x)[pi(x+h)-pi(x)] + O(h).             (5)

Não se precisa de Brun–Titchmarsh para este erro. A soma de V_n(x) é H/p+O(1) por comparação da soma de retângulos com integral (variação total limitada, integral do kernel 1). Para x no suporte, log x=log(n²/p)+O(1/N), logo

    sum_x V_n(x)/log x = H/[p log(n²/p)] + O(1/log N).

Os interiores dos suportes em x para diferentes n são disjuntos; os extremos têm peso zero. Dividindo por H~N e somando módulos de (5) e do erro de (4),

    sum_{N<=n<2N} | S_{p,n}/H - 1/[p log(n²/p)] |
       <<_c (N/p) exp(-c0(log N)^1/4) + h + 1/log N.              (6)

A estimativa de (4) custa Y/h vezes h, dividido por N, isto é N/p, não N²/p. Esse é o ganho da suavização sobre a simples restrição da exceção aos quadrados. Multiplique (6) por 2log p, some p<=N^c, divida por N. Por Mertens, sum log p/p=O(log N), sum log p<<N^c, h<=N^(1-delta)/p. Resulta erro médio O_c(log N exp(-c0(log N)^1/4)+N^-delta log N+N^(c-1)), tendendo a zero. Trata-se do erro relativo à soma determinística exata dos recíprocos, não ainda da taxa de convergência ao limite.

A soma determinística converge uniformemente em n:

    sum_{p<=N^c} 2log p/[p log(n²/p)] -> integral_0^c 2du/(2-u)=L(c).

De fato log n/log N=1+O(1/log N); a medida (1/log N) sum log p/p delta_{log p/log N} converge fracamente a du em [0,c] por Mertens. Não há átomo em u=0. Isto prova (1) para cada c fixo interior com corte congelado.

## 3. Extremo, corte móvel e uniformidade

Para qualquer 0<=c1<c2<=c_* use Brun–Titchmarsh no intervalo de q de comprimento H/p, p<= (2N)^c_*; log(H/p)>>log N. Com W<=15/8,

    (1/H)sum_{N^c1<p<=N^c2} 2log p S_{p,n}
          << (1/log N)sum_{N^c1<p<=N^c2} log p/p
          << c2-c1+1/log N

uniformemente em n, pelo teorema de Mertens na forma sum_{p<=x}log p/p=log x+O(1). O mesmo argumento mostra que mudar N^c para n^c altera o resultado em O(1/log N) uniformemente para c<=c_*. Assim passe de c<c_* ao extremo c_* por limite sucessivo. Uma malha finita de c em [0,c_*] e a monotonicidade da soma positiva U(n,c) e continuidade de L(c) dão (1) com supremo: para cada intervalo da malha, o desvio é limitado pelo maior dos desvios dos extremos mais o módulo de continuidade de L. Primeiro N->infinito, depois passo da malha->0. Nenhum uso de epsilon dependente de N no corolário.

## 4. Média do resto e desigualdade de frequência

Etapa 58, seção 4, obteve sum_{N<=n<2N} U(n) ~ 3N² 2log 2, pelo modo zero e transferência de fase de sqrt(pq). Seu lema bilinear usa Cauchy-Schwarz e segunda derivada, não distribuição de pares em janelas individuais. Para retirar o peso H da média, primeiro deduza sum_{n<M} U(n) ~ M² 2log 2 por decomposição em blocos diádicos até M. Os arredondamentos deixam no máximo um n por bloco; mesmo a cota trivial U(n)=O(n log n) basta para que todos esses extremos custem O(M log M)=o(M²). As caudas abaixo de M/2^j são O((M/2^j)²) pela cota macroscópica da própria etapa 58, somando blocos, com a constante ajustada para pequenas bases. Por soma parcial em n com fator 1/(2n+1), resulta (1/N) sum_{N<=n<2N} U(n)/H -> 2log 2. Equivalentemente, integre a medida cujo cumulativo é 2log 2 times M² contra 1/(2n+1). Subtraia (1) para obter (2). Note o erro possível: dividir a massa de 3N² pelo H médio sem controlar a correlação não prova o limite não ponderado; a soma parcial é necessária.

Como U(n)-U(n,c_*)>=0, para qualquer eta>0, as bases com U(n)/H>=T e U(n,c_*)/H<=L(c_*)+eta têm resto >=T-L(c_*)-eta. A primeira desigualdade de Markov aplicada ao resto, (2), e o fato de (1) excluir apenas o(N) bases dão (3) ao fazer eta->0. Para F_{Q_*} e o mínimo adaptativo use a equivalência pontual U+o(H) da etapa 112: eqs.(1),(3),(4), sendo suficiente a versão elementar mais fraca da eq.(3) (O(H/log log n) para a parte repetida) e a massa negativa desprezível de 111, seção 3. Assim a consequência não requer o lema recíproco 105–108. Não estenda a F_Q sem minimizar. Também não use a cota de frequência como cota pontual: mesmo uma única exceção é relevante para Legendre.

## 5. Fontes e testes

Fontes primárias: L. Guth e J. Maynard, New large value estimates for Dirichlet polynomials, Annals of Mathematics 203 (2026), 623–675, DOI 10.4007/annals.2026.203.2.6, Cor.1.4 p.3 na versão arXiv https://arxiv.org/pdf/2405.20552 (página conferida visualmente; a exceção é explicitamente sobre inteiros). H. Montgomery e R. Vaughan, The large sieve (1973), Teorema 2 e eq.(1.12), p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf (página conferida visualmente). Mertens na forma já deduzida na etapa 111. O limite global de U usa etapa 58, não uma nova prova integral de suas entradas. As deduções específicas (1)–(3) não são atribuídas aos autores das fontes.

Código semiprime_discrete_smoothing_test.js, corpo run executado efetivamente em V8; commit do código 8cc7b39d1d672adebaf63172137c18824a0edbc8, blob recuperado 190f09a6c3e49b8d778d8a4c84cb0f5248baf9d8. 992 janelas em cinco blocos N=32,64,128,256,512, corte congelado floor(N^(11/13)), h=max(1,floor(N^.94/p)) APENAS para testar a álgebra, não para certificar a faixa analítica no extremo. 33.056 identidades de Fubini e desigualdades de Lipschitz com numerador BigInt, 33.056 verificações de suportes disjuntos, 187.020 pares confirmados por enumeração de inteiros. O crivo guarda um fator primo <=sqrt nos compostos, não necessariamente o menor em geral; para semiprimos distintos é necessariamente o menor. A identidade dos pares e a cota de suavização usam inteiros exatos; médias, logs, e comparação independente de somas ponderadas usam ponto flutuante (tolerância 1e-10). Sem execução separada de Node ou Lean. Saída selecionada:

| N | U parcial/H média | U total/H média | resto/H média | erro absoluto médio frente à soma determinística |
|---:|---:|---:|---:|---:|
|32|0.65025451|0.96487473|0.31462022|0.10169791|
|64|0.69177022|1.03117445|0.33940424|0.07905182|
|128|0.73088658|1.08161453|0.35072795|0.06264519|
|256|0.78544754|1.11101433|0.32556679|0.05502854|
|512|0.80053829|1.14785582|0.34731753|0.04182090|

Os dados finitos não certificam o limite e nem ainda chegam perto do valor parcial 1.10009. O ganho demonstrado não vem de extrapolação numérica.

## 6. Decisão e limites

A etapa 112 excluiu a otimização de Q como fonte de redução macroscópica semiprima. Aqui quantificamos em L1 uma parcela que contém cerca de 79.35% da massa semiprima média (razão dos limites), e reduzimos a cota de frequência de U/H>=2 para 31.81%. A barreira de expoente é concreta: h=o(N/p) e h>=(N²/p)^(2/15+epsilon) só são simultaneamente possíveis por este método para p<N^(11/13), com margem; no extremo usamos continuidade, não o corolário diretamente. A região restante exige estimativa bilinear para pares primos (ou informação adicional sobre a densidade de zeros). Mesmo a faixa controlada ainda tem exceções: não há cota pontual decisiva. A próxima prioridade é a cauda 11/13<log p/log n<1 e sua concentração, ou a obtenção de informação que preserve a compensação entre setores. R_Q não melhorado; E_Q/H<2, limiar efetivo, originalidade científica, revisão independente e certificação Lean pendentes. Legendre e RH permanecem abertas. Somente branch de pesquisa; sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
