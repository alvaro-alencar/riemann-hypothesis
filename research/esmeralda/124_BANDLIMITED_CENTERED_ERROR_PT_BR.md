# Etapa 124 — Regularização espectral com erro absoluto quadrático em janelas individuais

13/12/2026. HEAD inicial confirmado 37ba4c3a9a3b8161c5bde68c6bcfeaa7a060bc8c (123); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 120,122,123,105,107–108,38,49,90,92,95,97–98,100,118,82,28–29. Mudança: não tentar um crivo absoluto de toda a massa triangular, cuja divergência foi demonstrada em 97–98. Depois do descarte assinado das primeiras âncoras pequenas e do descarte absoluto de repetidos, resta o setor livre de quadrados com rugosidade fixa. Neste setor obtemos uma nova cota PONTUAL de erro ao trocar o corte angular descontínuo de divisores (na derivada do coeficiente) por uma integral de banda espectral finita, preservando os sinais. A dedução abaixo é independente dos lemas assinados 105–108, de 65/77 e de RH. Sua utilização na redução TOTAL de E_Q reutilizaria aqueles lemas. Não demonstra Legendre.

## 1. Enunciado

Ponha X=n², Y=(n+1)², H=2n+1, L=log n, W(t)=30v²(1-v)², v=(t-X)/H na janela aberta, zero fora. Fixe 0<c<1 e denote por C_n(c) os t na janela, livres de quadrados, com r=omega(t)>=2 par e todos os fatores primos >n^c. Para t nesta classe, sejam a_i=log p_i/L e

    A(t)=sum_{d|t,d<=n} lambda(d) log(t/d²)
        = L sum_{d|t} lambda(d) (log(t/d²)/L)_+.

A igualdade vale porque n<sqrt(t)<n+1. Para qualquer real T>=1, defina

    A_T(t)/L = -(-1)^(r/2) 2^r/pi integral_0^T
                     phi(u/T) prod_i sin(u a_i) du/u²,
    phi(s)=1-6s²+6s³ (0<=s<=1/2),
           2(1-s)³ (1/2<=s<=1), zero para s>1.

Demonstramos incondicionalmente, uniformemente em T>=1 e n suficientemente grande em função de c,

    (1/H) sum_{t in C_n(c)} W(t) |A_T(t)-A(t)|
        <<_c T^-2 + n^-0.18/T.                             (1)

Em particular, T=log n permite erro absoluto O_c(H/log² n) na soma, inclusive sobre qualquer subconjunto escolhido depois de observar a janela e sob máscara (t,Q)=1 com Q arbitrário. Uma tolerância fixa pode ser alcançada com uma frequência máxima T FIXA suficientemente grande em função da tolerância e de c. A escala de frequência refere-se à variável normalizada log p/log n, não à fase de zeros da zeta. A cota de truncagem ABSOLUTA puramente algébrica da fórmula integral sem localização de divisores forneceria apenas O_c(1/T) após normalização. O ganho em (1) exige o lema aritmético de faixa estreita abaixo. Não se afirma que o erro quadrático seja ótimo nem que a soma de A_T tenha a cota necessária para Legendre.

## 2. Cota pontual de incidências próximas da raiz

Para 0<=s<=s0=1/100, defina M_n(s) como o número de pares ORDENADOS de inteiros positivos (d,e) com X<de<Y, P^-(de)>n^c, |log(e/d)|<=sL. Relaxamos liberdade de quadrados, paridade e máscara somente neste majorante positivo. Então

    M_n(s) <<_c H(sL+1/n)/L² + n^.81.                       (2)

A prova usa um crivo produto de dimensão 1 em cada variável, a segunda derivada e discrepância recíproca. Da condição sobre e/d segue

    R=n exp(-sL/2) <= d <= B=(n+1)exp(sL/2),
    log(B/R)=sL+log(1+1/n).

Os extremos são inclusões externas, não igualdades. Para n grande, R>=n^.99 e B<=n^1.01. Conte d,e divisíveis por l1,l2, respectivamente, com l_i<=n^.02, d na faixa, X<de<=Y (permitir Y só aumenta a contagem positiva final). A expressão com d=l1 j é a soma, em j, de

    floor(Y/(l1 l2 j))-floor(X/(l1 l2 j)).

O termo sem pisos é H log(B/R)/(l1 l2)+O(H/(l2 R)) por comparação harmônica, erro O(n^.01). Em uma caixa diádica d~P, P entre constantes vezes n^.99 e n^1.01, a fase f(j)=k Z/(l1 l2 j), Z=X ou Y, tem segunda derivada de módulo comparável a k Z l1²/(l2 P³). Graham–Kolesnik, Teorema 2.2, dá

    |sum_j exp(2pi i f(j))|
       << sqrt(k Z/(l2 P)) + sqrt(l2 P³/(k Z l1²))
       << sqrt(k) n^.505 + n^.525/sqrt(k).

Vale em qualquer subintervalo da caixa. Use Erdős–Turán (Teorema III) com K=floor(n^1/4). O custo de comprimento/K é O(n^.76); os dois outros custos são O(n^.63) e O(n^.525), pela soma em k com fator 1/k. Integrar a discrepância das partes fracionárias controla sua diferença frente a 1/2; os dois 1/2 se cancelam nos pisos. Some O(log n) caixas, inclusive caixas parciais. Extremos fechados da banda de d custam no máximo O(1+H/R)=O(n^.01) por fronteira, absorvidos. Assim, para todos l1,l2 indicados,

    C(l1,l2)= H log(B/R)/(l1 l2) + O(n^.76 log(2n)).         (3)

Nenhuma soma de Liouville nem estimativa de distribuição de primos curtos foi utilizada.

Escolha sigma=min(c/2,1/100), D=floor(n^sigma). Usamos pesos de Selberg xi_i suportados em i<=D livres de quadrados, xi_1=1, |xi_i|<=1, com

    sum_{i,j} xi_i xi_j/[i,j] = 1/G(D),
    G(D)=sum_{i<=D} mu²(i)/phi(i) >> log D.

Para explicitar a entrada, ponha y_e=sum_{i:e|i} xi_i/i. Pela identidade gcd(i,j)=sum_{e|gcd(i,j)} phi(e), a forma é sum_e phi(e)y_e². Escolha y_e=mu(e)/(phi(e)G(D)) para e sf<=D, zero fora, e inverta por Möbius. Temos xi_1=sum_e mu(e)y_e=1 e, para i sf, |xi_i|=(i/phi(i)) sum_{k<=D/i,(k,i)=1}mu²(k)/phi(k)/G(D)<=1, pois G(D) contém os kf, f|i, cuja soma em f multiplica por i/phi(i). Para i não sf xi_i=0. O limite inferior de G segue de G>=sum_{i<=D}mu²(i)/i e da densidade inferior positiva dos sf: #{i<=x:mu²(i)=0}<=x sum_{a>=2}a^-2<x. Soma parcial dá o log. Não precisamos da constante assintótica do denominador de dimensão 2.

O produto de quadrados (sum_{i|d}xi_i)^2(sum_{j|e}xi_j)^2 é 1 quando ambos são rugosos acima de n^c, e não negativo sempre. Expandir e usar (3) para l1=[i,i'], l2=[j,j']<=D². O principal separa EXATAMENTE nas duas formas quadráticas e vale H log(B/R)/G(D)^2. O erro custa O(D^4 n^.76 log(2n))=O(n^.81). Não pressupomos independência dos fatores reais. Isso prova (2), com G(D)>>_c L. Além disso, por um único crivo quadrático de dimensão 1 no próprio t, a contagem de inteiros rugosos na janela é O_c(H/L+D²)=O_c(H/L). Cada t<=Y com P^-(t)>n^c possui Omega(t)<=3/c para n grande e portanto d(t)<=2^(3/c). Logo a contagem de TODOS os pares de divisores rugosos na janela, sem restrição de razão, é O_c(H/L). Isso controla s>s0 sem extrapolar (2).

## 3. Convolução de banda finita: identidade e sinais

Seja K(x)=3/(8pi) (sin(x/4)/(x/4))^4, definido continuamente em zero, K_T(x)=T K(Tx). É uma densidade par não negativa, com transformada característica integral K(x)exp(i u x)dx = phi(|u|). Verificação: (sin(x/4)/(x/4))^4 é a função característica da soma de quatro uniformes independentes em [-1/4,1/4]. Sua densidade f(s) é a convolução das quatro caixas, suportada em [-1,1]; por inclusão-exclusão do volume do simplex, f(s)=(8/3) sum_{k=0}^4 (-1)^k binom(4,k)(s+1-k/2)_+³, f(0)=4/3. Inversão de Fourier (a característica é integrável) fornece a constante de normalização e f(s)/f(0)=phi(|s|) acima. Em particular a transformada de K_T zera fora de [-T,T]. O decaimento K(x)<< (1+|x|)^-4 dá primeiro e segundo momentos absolutos finitos.

Defina h(x)=x_+, h_T=h*K_T. Para x real, por simetria e média zero de K_T,

    h_T(x)-h(x)=integral_|x|^infinito (y-|x|) K_T(y)dy
              >=0,
    h_T(x)-h(x) << T^-1 (1+T|x|)^-2.                       (4)

A fórmula vale tanto x>=0 quanto x<0. Observe que não inferimos sinal para A_T-A, pois os coeficientes de Liouville alternam. Agora ponha x_d=log(t/d²)/L. Como r par, lambda(t/d)=lambda(d) e x_(t/d)=-x_d; sum_{d|t}lambda(d)=0. Da identidade |x|=(2/pi) integral_0^infinito (1-cos(ux)) du/u², convolução par e pareamento dos divisores dão

    sum_d lambda(d) h_T(x_d)
       = -1/pi integral_0^T phi(u/T) sum_d lambda(d) cos(u x_d) du/u².

A troca de integração é legítima pela identidade não negativa para |x-y| e primeiro momento finito, somando finitos divisores. A integral final é regular em zero, pois

    sum_d lambda(d) exp(i u x_d)
        = prod_i (exp(iu a_i)-exp(-iu a_i))
        = (2i)^r prod_i sin(u a_i).

Assim sua parte real é (-1)^(r/2)2^r prod sin, e o sinal EXTERNO é negativo. Em r=2 o coeficiente tem sinal positivo na identidade, conforme A(pq)=2log p. Isso prova exatamente a fórmula de A_T. Não substituímos o valor de lambda por sinal aleatório. O kernel físico W continua o mesmo e independente de T.

## 4. Transferência absoluta do erro à janela

Por (4), W<=15/8, e desigualdade triangular por divisor,

    sum_{t in C_n(c)} W(t)|A_T(t)-A(t)|
        << (L/T) sum_{d,e rugosos, X<de<Y}
                         (1+T|log(e/d)|/L)^-2.

Esta etapa deliberadamente relaxa tudo apenas na MAJORANTE DO ERRO, não no valor de A_T. A relaxação da soma triangular original em 97–98 divergia; aqui usamos a localização do erro perto de d=e. Para s>=0, (1+T s)^-2=integral_s^infinito 2T(1+T v)^-3 dv. Por Fubini a soma é integral_0^infinito M_n(v) 2T/(1+T v)^3 dv. De 0 a s0 use (2):

    <<_c (H/L)/T + H/(n L²) + n^.81,

pois integral_0^infinito v 2T/(1+T v)^3 dv=1/T. De s0 a infinito, use a contagem total O_c(H/L), obtendo O_c((H/L)(1+T s0)^-2). Multiplique por L/T e divida por H. Como T>=1 e s0 fixo, o último termo é O_c(T^-3), o primeiro O_c(T^-2), os demais O_c(n^-0.18/T) (log n absorvido na margem de expoente). Isso demonstra (1) para TODO T>=1, sem custo de união sobre subconjuntos ou módulos. A comparação com a truncagem bruta: o produto de senos tem módulo <=1 e 2^r<=2^(3/c), de modo que a integral sem phi acima de T é O_c(1/T) por inteiro normalizado por L; a contagem de rugosos dá apenas O_c(H/T) para a soma. A cota quadrática de erro acima não é uma estimativa assinada da própria integral.

Para T fixo, a próxima entrada a investigar é uma soma multiplicativa de banda finita, com coeficientes locais sin(u log p/L), suporte sf e r par, em intervalos de tamanho H. O ganho atual permite limitar rigorosamente a perda de uma análise por frequências compactas, ou usar T=log n com erro o(H) explícito. A redução NÃO permite estimar somente os valores médios macroscópicos dessa soma e inferir controle pontual. Também não se conclui automaticamente cancelamento no setor de >=6 fatores: os próprios sinos mudam de sinal e o fator (-1)^(r/2) deve permanecer. Para ligar ao E_Q total, primeiro fixar c suficientemente pequeno segundo 123 e tratar o custo de repetidos segundo 122; só depois escolher T em função de c. Constantes não efetivadas; nenhuma margem 2 alcançada. R_Q não foi melhorado nesta rodada.

## 5. Testes executados e fontes

Código bandlimited_centered_error_test.js. Corpo run executado duas vezes em V8 (segunda execução imediatamente antes de publicar esta versão). 36 vetores sintéticos de 2,4,6,8 pesos, 216 comparações da fase produto e 108 integrais comparadas por duas quadraturas independentes: convolução de K_T com o coeficiente deslocado (suporte compacto pois as duas somas afins anulam-se para r>=2) e expressão espectral. Quadraturas Simpson em ponto flutuante, tolerância 2e-7 na comparação. Nos casos físicos, crivo SPF até 1025²; 6 janelas, 1042 inteiros sf de paridade par; comparações de corte físico e dobramento em ponto flutuante, e 24 contagens de incidências por enumerações independentes, com razões racionais em aritmética inteira exata (produtos <2^53). A rugosidade de teste floor(n^.1) é ilustrativa, muito baixa; não representa a faixa assintótica nem certifica (2). Erro experimental absoluto refere-se a aproximação de A, não a uma aproximação da massa real de primos. As cotas analíticas não se inferem das quadraturas.

Saída efetiva:
{
  "convChecks": 108,
  "phaseChecks": 216,
  "stripChecks": 24,
  "bandChecks": 370,
  "identityChecks": 1042,
  "physicalTerms": 1042,
  "maxConvError": 6.266471785920658e-10,
  "maxPhaseError": 5.684341886080801e-13,
  "rows": [
    {
      "n": 32,
      "z": 1,
      "terms": 16,
      "errors": [
        {
          "T": 4,
          "absolute": 0.11220046205527633,
          "signed": -0.11220046205527633
        },
        {
          "T": 8,
          "absolute": 0.02580787054616095,
          "signed": -0.02580787054616095
        },
        {
          "T": 16,
          "absolute": 0.00722724322789764,
          "signed": -0.00722724322789764
        }
      ]
    },
    {
      "n": 64,
      "z": 1,
      "terms": 43,
      "errors": [
        {
          "T": 4,
          "absolute": 0.23765756323436515,
          "signed": -0.16033018458542023
        },
        {
          "T": 8,
          "absolute": 0.08905821714813783,
          "signed": -0.055049843568973196
        },
        {
          "T": 16,
          "absolute": 0.028246334087286846,
          "signed": -0.018002533878121597
        }
      ]
    },
    {
      "n": 128,
      "z": 1,
      "terms": 85,
      "errors": [
        {
          "T": 4,
          "absolute": 0.2490148090314902,
          "signed": -0.11802494838245209
        },
        {
          "T": 8,
          "absolute": 0.09704860526775887,
          "signed": -0.035478399332758224
        },
        {
          "T": 16,
          "absolute": 0.03311018616958685,
          "signed": -0.011148670948701133
        }
      ]
    },
    {
      "n": 256,
      "z": 1,
      "terms": 150,
      "errors": [
        {
          "T": 4,
          "absolute": 0.23047482568092756,
          "signed": -0.050809861040983714
        },
        {
          "T": 8,
          "absolute": 0.09960329432527004,
          "signed": -0.0004150882593915069
        },
        {
          "T": 16,
          "absolute": 0.04173483303200633,
          "signed": 0.0036517206315476447
        }
      ]
    },
    {
      "n": 512,
      "z": 1,
      "terms": 320,
      "errors": [
        {
          "T": 4,
          "absolute": 0.26507453901806866,
          "signed": -0.08892868936911173
        },
        {
          "T": 8,
          "absolute": 0.10956206402611167,
          "signed": -0.020628981361327143
        },
        {
          "T": 16,
          "absolute": 0.04352687572063767,
          "signed": -0.005591298583279055
        }
      ]
    },
    {
      "n": 1024,
      "z": 2,
      "terms": 428,
      "errors": [
        {
          "T": 4,
          "absolute": 0.25828871550869387,
          "signed": -0.0661470978799371
        },
        {
          "T": 8,
          "absolute": 0.09766075551309894,
          "signed": -0.005838189812510502
        },
        {
          "T": 16,
          "absolute": 0.033362751748178585,
          "signed": 0.001048355932704436
        }
      ]
    }
  ]
}

Fontes: P. Erdős e P. Turán, On a problem in the theory of uniform distribution I (1948), Teorema III, p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf (página visualizada); S. W. Graham e G. Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2, p.8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf (página visualizada, fonte expositiva da desigualdade clássica); H. Montgomery e R. Vaughan, The large sieve (1973), p.121, https://personal.science.psu.edu/~rcv4/personal/Publications/large_sieve.pdf (URL desta referência também acessível como https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf , página visualizada; contexto dos métodos de crivo, não atribuição de (2) a esses autores). O crivo produto foi explicitamente derivado acima para evitar supor uma assíntota de pares primos. A escolha do regularizador e (1) são deduções desta rodada, sem reivindicar prioridade científica.

Decisão: explorar regularização logarítmica com controle aritmético de erro em vez de repetir cotas brutas para todos os setores. O resultado novo é um erro ABSOLUTO pontual que decresce quadraticamente com a banda espectral e permanece válido para seleção posterior de termos. Não é uma cota suficiente para E_Q/H<2, não exclui janelas excepcionais, não resolve o setor rugoso, não melhora os quadrados próprios R_Q. Sem demonstração de Legendre/RH, revisão independente ou certificação Lean; sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
