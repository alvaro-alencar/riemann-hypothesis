# Etapa 160 — Projeção condicional determinística e três novas cotas inferiores

15/12/2026. HEAD de partida d4289e7f3a709c5ea484ee0c25fd72d0032ab390 (159), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 156, 158, 159. Resultado sobre a série contínua auxiliar da 158, NÃO sobre E_Q/H; não é uma prova de Legendre ou RH. Sem revisão independente, formalização Lean ou reivindicação de prioridade.

## 1. Resultado

Para os coeficientes m_k da 158, as seguintes cotas inferiores são obtidas por cálculo inteiro com controle explícito de erro de projeção:

| k | norma média projetada (decimal indicativo) | erro majorado | cota inferior (decimal indicativo) | numerador inferior sobre 2^48 |
|---|---:|---:|---:|---:|
| 3 | 0.894535845697 | 0.028609196039 | 0.865926649658 | 243736683545844 |
| 4 | 0.774337893811 | 0.047729438549 | 0.726608455263 | 204522098023017 |
| 5 | 0.605769579649 | 0.070614419172 | 0.535155160478 | 150632786332304 |

Em particular m_3>0.85, m_4>0.70, m_5>0.50. A soma dos seis limites calculados por esta rotina (inclusive k=0,1,2) excede 5.0256. Substituir os três primeiros pelos limites mais fortes de 158–159 dá soma inferior superior a 5.0534. Ainda não alcança 2 exp(2 gamma), aproximadamente 6.344; NÃO se demonstrou que o principal profundo excede 2.

## 2. Normalização e projeção condicional

Na representação da 158, c_0=1, r_i=c_(i-1)/c_i têm densidade 2r dr em (0,1), independentes. Defina S_r f(x)=f(x/r)/r e D_1 f(x)=(f(x-1)-f(x+1))/2. Ao normalizar a escala pelo último c_i, o estado passa de f para D_1 S_r f; a norma L1 não muda na normalização. Inicialmente g_a é a convolução das uniformes em [-a,a] e [-1,1], a uniforme em (0,1).

Particione (0,1) em B intervalos I_H=((H-1)/B,H/B], H=1,...,B; probabilidade P_H=(2H-1)/B². Defina operador L_H f=E[D_1 S_r f | r em I_H]. São contrações L1, pois D_1 é metade de uma diferença de isometrias e S_r é isometria. Por independência, o estado condicional exato da trajetória H_1,...,H_k é L_(H_k)...L_(H_1) E_a g_a. Jensen dá

    m_k >= sum_paths (prod_i P_(H_i)) ||estado condicional exato||_1.

A desigualdade tem sentido inferior; nunca se troca a média de normas por norma da média como igualdade. O condicionamento é apenas no modelo contínuo, não uma hipótese de independência para os fatores aritméticos.

## 3. Volumes finitos e erro de discretização

Para h=1/M, P_h f substitui f por sua média em cada célula de largura h. Para f de variação total finita,

    ||P_h f-f||_1 <= (h/2) TV(f).

De fato, para cada célula J, a diferença se limita por h^(-1) integral_J integral_J |f(x)-f(y)| dx dy. Integrar a medida de variação sobre o intervalo entre x,y dá peso 2(t-l)(u-t)/h <= h/2 para J=[l,u], e somar prova a desigualdade. TV(D_1 S_r f)<=TV(f)/r e E(1/r)=2. Assim o erro médio do novo passo, usando os ESTADOS APROXIMADOS anteriores, é no máximo o erro médio anterior mais h vezes a média ponderada de TV desses estados, mais o erro de arredondamento. Isso evita a majorante grosseira 2^k de TV. A projeção preserva suporte dentro de [-(k+2),k+2], massa total (1 em k=0, 0 depois) e paridade (-1)^k.

Para inicialização, aproximar a por pontos médios de A células uniformes. Se u é uniforme em [-1,1], ||g_a-g_b||_1 <= E|a u-b u|=|a-b|/2, porque translações da densidade uniforme em [-1,1] têm distância L1 <= distância de translação. Logo o erro da média é <=1/(8A). TV(g_a)<=1 por convolução da uniforme em [-1,1], e o erro de P_h <=h/2. A CDF de g_a no semieixo positivo é (1+x)/2 para x<=1-a, 1-(1+a-x)^2/(8a) para 1-a<x<1+a, e 1 depois. Sua avaliação nos pontos racionais e a média dos A valores usam BigInt, erro <=2/S em cada nó, S=2^48. A interpolação linear de CDF equivale exatamente à projeção por médias de célula. Uma CDF com erro de nó <=eps em N células no semieixo positivo tem erro L1 na densidade interpolada <=4N eps, por soma das diferenças consecutivas e simetria. Portanto erro inicial <=1/(8A)+1/(2M)+16M/S.

## 4. Integração racional rápida e arredondamento dirigido

Representar a CDF F nos nós i/M positivos, com interpolação afim, em unidades 1/S. Seja N=(k+2)M e t a massa total. Para avaliar

    A_H(i)=integral_0^(H/B) 2r F(i/(Mr)) dr,

no caso i>0, mudar para o índice contínuo i/r. Se iB>=NH, a CDF é constante t. Caso contrário, j=floor(iB/H)>=1. Nas células completas l>=j+1 até N-1, os pesos exatos dos valores F(l/M), F((l+1)/M) são respectivamente i²/[l²(l+1)] e i²/[l(l+1)²], obtidos integrando as duas funções afins de interpolação contra 2r dr entre i/(l+1) e i/l. O trecho r<=i/N contribui (i/N)² t. Para a célula parcial j, ponha b=H/B, d=b-i/(j+1). Os pesos são (j+1)d² e b²-(i/(j+1))²-(j+1)d²; ambos não negativos. O caso i=0 é simplesmente b²F(0). Usar somas de sufixo dos pesos sem o fator i² evita enumerar cada célula a cada nó.

Para x<0, F(-x)=t-sF(x), s=(-1)^k. Subtrair A_(H-1) de A_H, dividir por P_H e aplicar a diferença com sinal de D_1 aos nós i-M e i+M. Dividir por 2, sem trocar o sinal. O ponto final do suporte tem CDF zero depois de D_1. No caso de saída par, CDF(0)=0. O código verifica essas condições.

Todos os coeficientes racionais são truncados para múltiplos de 1/Q, Q=2^80. Nas células completas o fator i² multiplica o erro dos dois coeficientes por célula; como |F|<=2 (verificado em cada nó de cada estado calculado) e i<=N, erro de uma integral A_H, incluindo a simetria negativa, <=2(2N³+4)/Q. Na diferença de quatro integrais, com fator 1/(2P_H), P_H>=1/B², mais truncagem final de CDF <1/S, erro de nó <=4B²(2N³+4)/Q+1/S. Em unidades 1/S, usa-se ceil(4B²(2N³+4)S/Q)+1, seguido do fator 4(N+M) para a densidade.

As normas e TV dos estados são calculadas por diferenças inteiras de CDF: a norma é 2 vezes a soma dos módulos das massas das células positivas; a TV é M vezes a soma dos módulos das diferenças das massas, incluindo os dois extremos externos e a eventual mudança de sinal na origem. O peso de trajetória é o inteiro prod(2H_i-1), denominador B^(2k). Todas as somas, divisões com teto do erro e comparações de limite usam BigInt. Os decimais são apenas impressão; o certificado é a fração com denominador S. A recorrência do erro médio é rigorosa por contração e desigualdade triangular, não por ajuste a dados.

## 5. Execução e verificação

Arquivo conditional_projection_160.js. Execução Node.js local com B=8,M=256,K=5,A=64, duas vezes, saídas coincidentes; também execução de controle B=4,M=128,K=4,A=32. Na execução principal há 1,8,64,512,4096,32768 trajetórias por nível (37449 estados). As verificações de CDF, paridade, positividade dos pesos parciais e comparações com os limites conhecidos de m_0,m_1,m_2 passaram. As comparações-alvo m_3>85/100, m_4>70/100, m_5>50/100 passaram. Nenhuma chamada de build remoto. Uma exploração preliminar de projeções com aritmética de ponto flutuante foi descartada como prova; os resultados acima são os da rotina inteira, com controle de erro deduzido nesta nota.

## 6. Próxima decisão

A barreira para esta certificação é a perda por Jensen nos grupos amplos e o crescimento B^k; aumentar M isoladamente não recupera essa perda. Explorar partição adaptativa, preservação de sinais ou método que limite inferiormente a norma sem tantas trajetórias. Não confundir limite inferior de expressão relaxada com limite inferior de E_Q/H. Separadamente, avançar a auditoria da paridade aritmética no crivo e dos quadrados próprios. Não se obteve nova estimativa pontual para E_Q ou R_Q, nem prova de Legendre/RH.

Fonte primária de contexto para a passagem de Mertens da 158: J. B. Rosser e L. Schoenfeld, Approximate formulas for some functions of prime numbers (1962), p.68, eqs. (2.30)–(2.32), https://doi.org/10.1215/ijm/1255631807. Os novos argumentos são deduzidos diretamente no modelo contínuo da 158 e não dependem de hipótese de zeros. Nenhum force, merge, PR upstream ou build remoto solicitado.
