# Etapa 02 — Admissibilidade e contramodelo de localização

09/12/2026. Continuação de AUDIT_PT_BR.md. Pesquisa independente, não é uma refutação de RH, demonstração de Legendre ou reivindicação de prioridade. Nenhum arquivo da prova upstream foi alterado.

## 1. Localização exata do obstáculo no código Lean

Todas as referências abaixo estão fixadas no commit upstream 0799eb736d828bc0009fa33d0c82c3e8db1fd56b.

- [AdmissibleData.lean:111–131](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/Data/AdmissibleData.lean#L111-L131): logX_le_logX₁ impõe 1000 log x <= log x₁; logX₁_le_logB e log_logX₁_le_log_logB impõem x₁^100 <= b e (log x₁)^6 <= log b. O número de levantamentos m está entre sqrt(x) e 2 sqrt(x); r entre x^5 e 3x^5. Não são parâmetros livres.
- [Existence.lean:725–756](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/Data/Existence.lean#L725-L756): a construção escolhe x₁=floor(exp(x^(epsilon/6))) e log b aproximadamente x^epsilon.
- [PrimeSums.lean:186–193](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/PrimeSums.lean#L186-L193): rem = a [B (R_q(x)-R_q(x₁)) + A R_1(x₁)], com A=#aPlaces, B=#bPlaces. O q, d permanecem fixos.
- [PrimeSums.lean:195–224](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/PrimeSums.lean#L195-L224): o controle da diferença de primeSum é unilateral e linear no incremento da ordem; não fornece estimativa de curvatura.
- [MainInequality.lean:135–194](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/MainInequality.lean#L135-L194): comparação do covolume e índice. As linhas 188–194 de fato demonstram a versão intermediária m rem <= 56 f a log^4 b, antes da absorção por log b.
- [OneSidedBound.lean:52–70](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/OneSidedBound.lean#L52-L70): usa f=phi(q) A e A/B <= log b para derivar a estimativa de R_q(x).

Para n>=2, x=n² e x₁=(n+1)² não satisfazem x₁>=x^1000. Não se pode reaplicar star_inequality com esses dois cortes substituídos diretamente.

A versão intermediária de star fornece em papel, pela divisão por m a B>0,

    R_q(x) <= 56 phi(q) (A/B) log^4(b)/m
               + R_q(x₁) - (A/B) R_1(x₁).

O ganho de um log frente à absorção usada no código não modifica a barreira de escala. Não foi introduzida nova prova Lean.

## 2. Lema de obstrução (demonstração matemática em texto)

Existe uma sequência artificial w_k em [0,2], k inteiro positivo, para a qual

    S(x) = sum_{k<=x} w_k (1/k - 1/x)
         = log x + gamma - 1 + O(1/x),

mas w_k=0 para todo inteiro k estritamente entre n² e (n+1)², para infinitos n.

Aqui gamma é a constante de Euler–Mascheroni, e os pesos NÃO são Lambda(k) ou lambdaKResidueClass. O resultado mostra que nem positividade dos pesos, convexidade na coordenada recíproca e um erro global bilateral O(1/x) bastam, como informações abstratas, para garantir massa positiva em toda janela entre quadrados. Não é contraexemplo aritmético à conjectura de Legendre, nem uma impossibilidade de aproveitar as estruturas aritméticas da prova.

### 2.1 Construção

Comece com pesos w_k=1 para todos os k. Selecione n=2^j, j>=3. Defina a=n², b=(n+1)², L=b-a-1=2n. Os três blocos de L inteiros são

    I_L = {a-L+1,...,a},
    I_M = {a+1,...,b-1},
    I_R = {b,...,b+L-1}.

Os blocos completos correspondentes a n e 2n não se intersectam: o primeiro termina em n²+4n, o próximo começa em 4n²-4n+1, e n>=8.

Sejam mu_L, mu_M, mu_R as médias de 1/k em cada bloco. Temos mu_L>mu_M>mu_R. Ponha alpha=(mu_M-mu_R)/(mu_L-mu_R), logo 0<alpha<1.

Modifique os pesos em I_L, I_M e I_R por delta_k=alpha, -1 e 1-alpha, respectivamente; fora dos blocos, delta_k=0. Assim w_k=1+delta_k permanece em [0,2] e desaparece em I_M.

Dois momentos se conservam exatamente:

    sum delta_k = L(alpha - 1 + 1-alpha)=0;
    sum delta_k/k = L(alpha mu_L - mu_M + (1-alpha)mu_R)=0.

### 2.2 Controle global

O efeito de um bloco sobre S(x) é E_n(x)=sum delta_k(1/k-1/x)_+.
Se x estiver antes do bloco, todos os pesos positivos são nulos. Se x estiver depois, os dois momentos conservados implicam E_n(x)=0.

Dentro do bloco, escreva lo=a-L+1 e hi=b+L-1. Para n>=8, lo>=3a/4, hi<=3a/2, hi-lo<6n, e sum |delta_k|=2L=4n. Logo

    |E_n(x)| <= 4n (1/lo - 1/hi)
               <= 32/a <= 48/x.

No máximo um bloco está parcialmente atravessado em qualquer x. Os demais dão contribuição zero. A sequência inicial com pesos 1 tem S_0(x)=H_floor(x)-floor(x)/x=log x+gamma-1+O(1/x), pela estimativa clássica da soma harmônica. Conclui-se S(x)=S_0(x)+O(1/x) para todo x->infty, mas as janelas centrais escolhidas estão vazias.

### 2.3 Relação com a janela triangular

Use u_-=1/b, u_+=1/a, u_0=(u_-+u_+)/2, delta=(u_+-u_-)/2 e D2 f=f(u_-)-2f(u_0)+f(u_+), conforme AUDIT_PT_BR.md.

Como a janela triangular tem suporte estrito em (a,b), a soma ponderada local é zero para cada n escolhido. Portanto, se R(x)=S(x)-log x-gamma+1, então

    D2[R(1/u)] = -log(u_0²/(u_- u_+)).

A curvatura negativa do resto cancela exatamente o termo principal positivo, de ordem x^(-1) para h~sqrt(x). A estimativa global R=O(1/x) não exclui essa situação. Uma estimativa abstrata R=o(1/x), ou diretamente um limite inferior quantitativo para D2 R, seria uma informação diferente; a primeira não é consequência do teorema citado.

## 3. Consequência para o programa Esmeralda

Não buscar apenas uma redução do expoente do erro global, nem substituir x₁ por um quadrado adjacente. O contramodelo conserva dois momentos e deixa invisíveis ao peso acumulado buracos completos da escala desejada.

Alvo: explorar informação aritmética além da positividade e do tamanho de R. Dois eixos:
1. Comparar a estrutura de primeSum, seus operadores de divisibilidade e de norma, para uma família comum de cortes próximos. Investigar se erros de três comparações podem ser correlacionados com os sinais +,-2,+, sem assumir que cada termo é pequeno. Verificar primeiro se é possível manter o mesmo campo, pesos, nível e espaços de formas; nenhuma construção admissível desse tipo está demonstrada.
2. Estudar uma cota local para a soma sobre zeros com o peso triangular ou um kernel suave. Isolar a faixa |gamma|~sqrt(x), sua contribuição de fase e o orçamento de erro de potências próprias. Comparar com a literatura de intervalos curtos antes de alegar novidade.

Um resultado para quase todos os n não prova Legendre para todo n. A eventualidade, se usada para fechar a prova, necessita limiar efetivo ou argumento adicional cobrindo a faixa finita.

## 4. Testes reproduzíveis

python research/esmeralda/scale_obstruction_test.py

Execução local nesta etapa: 4 testes passaram em 0.354 s. Usou Fraction (aritmética racional exata): conservação dos momentos, cancelamento fora do bloco, estimativa/envelope e disjunção de blocos, anulação da segunda diferença de S nas janelas. Os testes confirmam exemplos finitos; a afirmação para infinitos blocos vem da demonstração matemática acima, não da simulação.

Lean/Lake não instalados no ambiente local. Nenhuma certificação formal nova, nenhum build remoto, nenhum PR upstream. A identidade de localização e este contramodelo devem ser formalizados separadamente antes de serem tratados como teoremas Lean verificados.
